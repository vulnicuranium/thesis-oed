"""
Interval methods for nonlinear least squares that go beyond the Fisher (Gauss-Newton) Wald interval (C2).

All functions take a design `D` and a model `model(theta, D)` (predicted fade) as in `CalendarModel`, and work for
any design type that `CalendarModel.fit_nls` accepts.

Methods
  profile_ci          profile-likelihood interval with sigma profiled out (likelihood-ratio / F criterion)
  sandwich_cov        cluster-robust (Liang-Zeger) covariance with cells as clusters, small-G correction
  wild_cluster_boot   wild cluster bootstrap (Rademacher weights per cell) on NLS residuals
  boot_t_ci           cluster bootstrap-t (percentile-t) interval using the Fisher SE as the studentizer
  interval_table      every interval at once, as a vector of NamedTuples, one per parameter
"""
module Inference

using LinearAlgebra, Statistics, Random, ForwardDiff, Distributions
using ..CalendarModel: fit_nls, subset_rows, with_y

export profile_ci, sandwich_cov, wild_cluster_boot, wild_cluster_boot_t, boot_t_ci, interval_table, chisq_q

chisq_q(level) = quantile(Chisq(1), level)

"""Levenberg-Marquardt on the residual closure `res` starting from `th0`; returns (theta, rss)."""
function lm_minimize(res, th0; maxit=200)
    th = float.(th0)
    r = res(th)
    rss = dot(r, r)
    lambda = 1e-3
    for _ in 1:maxit
        J = ForwardDiff.jacobian(res, th)
        H, g = J' * J, J' * r
        accepted = false
        for _ in 1:40
            step = -((H + lambda * Diagonal(max.(diag(H), 1e-12))) \ g)
            r_new = res(th .+ step)
            rss_new = dot(r_new, r_new)
            if isfinite(rss_new) && rss_new < rss
                th, r, rss_old, rss = th .+ step, r_new, rss, rss_new
                lambda = max(lambda / 3, 1e-12)
                accepted = rss_old - rss >= 1e-13 * rss
                break
            end
            lambda *= 4
        end
        accepted || break
    end
    return th, rss
end

"""Profiled RSS with component j fixed at value v, re-optimizing the remaining components from `start`."""
function profile_rss(D, model, j, v, start)
    yf = 1 .- D.y
    free = setdiff(1:length(start), j)
    function res(th_free)
        th = similar(th_free, length(start))
        th[free] .= th_free
        th[j] = v
        return yf .- model(th, D)
    end
    th_free, rss = lm_minimize(res, start[free])
    full = copy(start); full[free] .= th_free; full[j] = v
    return rss, full
end

"""
Profile-likelihood interval for component j of the NLS estimate.

With sigma^2 profiled out, the log-likelihood ratio is n * log(RSS(theta_j) / RSS_hat), compared with the
chi-square(1) quantile at `level`. The boundary is bracketed by stepping outward in units of `se_j` and then
located by bisection (tolerance `tol * se_j`). Returns (lo, hi) with ±Inf when no crossing is found within
`max_steps` steps (a practically non-identifiable direction, in the sense of Raue et al. 2009).

The statistic treats the n rows as independent. Pass `n_eff` (e.g. the number of cells) to scale it by an
effective sample size instead; this is a heuristic bound, not a likelihood for clustered data.
"""
function profile_ci(D, theta_hat, rss_hat, j; model, se_j=nothing, level=0.95, step=0.25, max_steps=80, tol=1e-3,
                    n_eff=nothing)
    # n_eff replaces the row count in the likelihood ratio; rows within a cell are not independent, so the
    # row count overstates the evidence and the number of cells is the conservative alternative
    n = n_eff === nothing ? length(D.y) : n_eff
    crit = chisq_q(level)
    se = se_j === nothing ? max(abs(theta_hat[j]) * 0.05, 1e-6) : se_j
    function bound(dir)
        start = copy(theta_hat)
        v_in, v_out = theta_hat[j], theta_hat[j]
        found = false
        for k in 1:max_steps
            v = theta_hat[j] + dir * k * step * se
            rss_v, th_v = profile_rss(D, model, j, v, start)
            start = th_v                       # warm start along the profile
            if n * log(rss_v / rss_hat) > crit
                v_out = v; found = true; break
            end
            v_in = v
        end
        found || return dir * Inf
        for _ in 1:60
            v_mid = (v_in + v_out) / 2
            rss_v, th_v = profile_rss(D, model, j, v_mid, start)
            if n * log(rss_v / rss_hat) > crit
                v_out = v_mid
            else
                v_in = v_mid; start = th_v
            end
            abs(v_out - v_in) < tol * se && break
        end
        return (v_in + v_out) / 2
    end
    return (bound(-1.0), bound(+1.0))
end

"""
Cluster-robust (sandwich) covariance for NLS with cells as clusters.

V = (J'J)^-1 [ sum_c J_c' r_c r_c' J_c ] (J'J)^-1, scaled by G/(G-1) * (n-1)/(n-p) (the usual CR1 correction).
Consistent as the number of cells grows, whatever the within-cell correlation and heteroskedasticity.
"""
function sandwich_cov(J, r, cell)
    n, p = size(J)
    G = maximum(cell)
    meat = zeros(p, p)
    for c in 1:G
        idx = findall(==(c), cell)
        isempty(idx) && continue
        s = J[idx, :]' * r[idx]
        meat .+= s * s'
    end
    bread = inv(J' * J)
    corr = G / (G - 1) * (n - 1) / (n - p)
    return corr .* (bread * meat * bread)
end

"""
Wild cluster bootstrap: y* = f(theta_hat) + w_c * r, w_c Rademacher per cell, refit; returns the draw matrix.

Keeps the design fixed (no cell resampling), so it is defined even with one cell per condition, where the
pairs cluster bootstrap degenerates. Reference: Cameron, Gelbach and Miller (2008).
"""
function wild_cluster_boot(D, theta_hat, resid, B, rng; model)
    fitted = 1 .- (1 .- D.y .- resid)        # Q_rel fitted values = 1 - fade_hat
    G = maximum(D.cell)
    draws = Vector{Vector{Float64}}()
    for _ in 1:B
        w = rand(rng, (-1.0, 1.0), G)
        ystar = fitted .- w[D.cell] .* resid     # residual sign flipped per cell, fade convention
        try
            push!(draws, fit_nls(with_y(D, ystar), theta_hat; model=model).theta)
        catch
            continue
        end
    end
    return reduce(hcat, draws)'
end

"""
Wild cluster bootstrap-t: as `wild_cluster_boot`, but each draw is studentized by its own cluster-robust
(sandwich) standard error. Returns (draws, tstats), both B x p; tstats[b, j] = (theta*_j - theta_hat_j) / se*_j.

The percentile-t interval theta_hat_j - q_{1-a/2} se_j, theta_hat_j - q_{a/2} se_j (see `boot_t_ci`, with the
sandwich se_j of the original fit) is the variant with the best record at 5-30 clusters
(Cameron, Gelbach and Miller 2008).
"""
function wild_cluster_boot_t(D, fl, B, rng; model)
    theta_hat, resid = fl.theta, fl.resid
    fitted = D.y .+ resid
    G = maximum(D.cell)
    draws = Vector{Vector{Float64}}()
    tstats = Vector{Vector{Float64}}()
    for _ in 1:B
        w = rand(rng, (-1.0, 1.0), G)
        ystar = fitted .- w[D.cell] .* resid
        try
            r = fit_nls(with_y(D, ystar), theta_hat; model=model)
            se = sqrt.(abs.(diag(sandwich_cov(r.J, r.resid, D.cell))))
            push!(draws, r.theta)
            push!(tstats, (r.theta .- theta_hat) ./ se)
        catch
            continue
        end
    end
    return reduce(hcat, draws)', reduce(hcat, tstats)'
end

"""
Percentile-t interval from cluster-bootstrap draws that carry their own Fisher SE.

`draws_t` holds (theta*_j - theta_hat_j) / se*_j for the parameter; the interval is
theta_hat_j - q_{1-a/2} se_j, theta_hat_j - q_{a/2} se_j.
"""
function boot_t_ci(theta_j, se_j, draws_t; level=0.95)
    a = (1 - level) / 2
    return (theta_j - quantile(draws_t, 1 - a) * se_j, theta_j - quantile(draws_t, a) * se_j)
end

"""
Every interval for one fitted dataset, as a vector of NamedTuples (one per parameter).

`fl` is the `fit_nls` result; `mm` the `fit_mixed` result or `nothing`; `boot` a draw matrix from
`cluster_bootstrap` or `nothing`; `wild` a draw matrix from `wild_cluster_boot` or `nothing`; `wild_t` the
t-statistic matrix from `wild_cluster_boot_t` or `nothing`.
Profile intervals are computed when `profile=true`. Interval endpoints are stored as (lo, hi) pairs.
"""
function interval_table(D, fl, names; model, mm=nothing, boot=nothing, wild=nothing, wild_t=nothing, profile=true,
                        level=0.95)
    zq = quantile(Normal(), 1 - (1 - level) / 2)
    se_f = sqrt.(diag(fl.cov))
    V_s = sandwich_cov(fl.J, fl.resid, D.cell)
    se_s = sqrt.(abs.(diag(V_s)))
    ncell = length(unique(D.cell))
    out = NamedTuple[]
    for j in eachindex(names)
        th = fl.theta[j]
        pr = profile ? profile_ci(D, fl.theta, fl.rss, j; model=model, se_j=se_f[j], level=level) : (NaN, NaN)
        prc = profile ? profile_ci(D, fl.theta, fl.rss, j; model=model, se_j=se_f[j], level=level, n_eff=ncell) : (NaN, NaN)
        wt = wild_t === nothing ? (NaN, NaN) : boot_t_ci(th, se_s[j], wild_t[:, j]; level=level)
        bw = boot === nothing ? (NaN, NaN) : (th - zq * std(boot[:, j]), th + zq * std(boot[:, j]))
        bp = boot === nothing ? (NaN, NaN) : (quantile(boot[:, j], (1 - level) / 2), quantile(boot[:, j], 1 - (1 - level) / 2))
        wp = wild === nothing ? (NaN, NaN) : (quantile(wild[:, j], (1 - level) / 2), quantile(wild[:, j], 1 - (1 - level) / 2))
        mx = mm === nothing ? (NaN, NaN) : (mm.theta[j] - zq * mm.se[j], mm.theta[j] + zq * mm.se[j])
        push!(out, (param=names[j], est=th, est_mixed=mm === nothing ? NaN : mm.theta[j],
                    se_fisher=se_f[j], se_sandwich=se_s[j],
                    se_boot=boot === nothing ? NaN : std(boot[:, j]),
                    se_mixed=mm === nothing ? NaN : mm.se[j],
                    fisher_lo=th - zq * se_f[j], fisher_hi=th + zq * se_f[j],
                    sandwich_lo=th - zq * se_s[j], sandwich_hi=th + zq * se_s[j],
                    profile_lo=pr[1], profile_hi=pr[2],
                    bootwald_lo=bw[1], bootwald_hi=bw[2], bootpct_lo=bp[1], bootpct_hi=bp[2],
                    wild_lo=wp[1], wild_hi=wp[2], mixed_lo=mx[1], mixed_hi=mx[2],
                    profilecell_lo=prc[1], profilecell_hi=prc[2], wildt_lo=wt[1], wildt_hi=wt[2]))
    end
    return out
end

end # module
