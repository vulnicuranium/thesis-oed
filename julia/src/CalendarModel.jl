"""
Calendar-aging model and estimation utilities (Julia port of `src/calendar_model.py`).

Model (power law in time, Arrhenius in temperature, free effect per SoC level):

    Q_rel(t) = 1 - k * (t^z - t0^z)
    log k    = log_k_ref - (Ea / R) * (1/T - 1/T_ref) + delta[SoC level]     (delta = 0 at SoC 0.5)

Q_rel is normalized to each cell's first regular check-up at time t0; time is in years. The mixed model adds a
cell-level random effect on log k, b_c ~ N(0, tau^2), integrated out by adaptive Gauss-Hermite quadrature.

Parameter vector: theta = [log_k_ref, Ea_kJ, delta_1, ..., delta_L, z].

The estimation routines (`fit_nls`, `fit_mixed`, `cluster_bootstrap`, `simulate`) are written against a small
interface rather than the `Design` type, so that other designs (e.g. `StroeblModels.CycleDesign`) can reuse them.
A design `D` must provide fields `y`, `cell`, `cell_ids`, `cond`, `conds`, and methods `with_y(D, y)` and
`subset_rows(D, rows)`; the model is any `model(theta, D)` returning the predicted fade `1 - Q_rel`.
"""
module CalendarModel

using DataFrames, Parquet2, LinearAlgebra, ForwardDiff, Optim, Random, Statistics

export Design, load_calendar, param_names, fade, fade_saturated, fade_saturated_lin, fit_nls, fit_mixed, cluster_bootstrap, simulate,
       subset_rows, with_y, soc, fim, nls_jacobian, powdiff, entry_capacity,
       fim_cluster, cell_information, pooled_cell_bootstrap, residual_bootstrap

const R_GAS = 8.314462618        # J / (mol K)
const T_REF = 296.15             # K (23 degC)
const SOC_REF = 0.5
const REGULAR = ("CU", "exCU")
const ENTRY_KIND = "ET_T23"

# Observations in model-ready form. `lvl` indexes the non-reference SoC levels (0 = SoC 0.5).
struct Design
    y::Vector{Float64}           # Q_rel
    t::Vector{Float64}           # years
    t0::Vector{Float64}          # years, first regular check-up of the cell
    arr::Vector{Float64}         # 1/T - 1/T_ref
    lvl::Vector{Int}
    cell::Vector{Int}
    cond::Vector{Int}
    levels::Vector{Float64}
    cell_ids::Vector{String}
    conds::Vector{String}
    socv::Vector{Float64}        # storage SoC of each row (continuous; lvl is its index for the per-level model)
end

# Ten-argument constructor kept for older callers: SoC is recovered from the level index
Design(y, t, t0, arr, lvl, cell, cond, levels, cell_ids, conds) =
    Design(y, t, t0, arr, lvl, cell, cond, levels, cell_ids, conds, [l == 0 ? SOC_REF : levels[l] for l in lvl])

with_y(D::Design, y) = Design(y, D.t, D.t0, D.arr, D.lvl, D.cell, D.cond, D.levels, D.cell_ids, D.conds, D.socv)

function subset_rows(D::Design, rows)
    Design(D.y[rows], D.t[rows], D.t0[rows], D.arr[rows], D.lvl[rows], D.cell[rows], D.cond[rows],
           D.levels, D.cell_ids, D.conds, D.socv[rows])
end

"""Storage SoC of each row."""
soc(D::Design) = D.socv

"""Absolute temperature of each row."""
temperature(D::Design) = 1 ./ (D.arr .+ 1 / T_REF)

param_names(D::Design) = vcat(["log_k_ref", "Ea_kJ"], ["delta_soc" * string(round(s; digits=2)) for s in D.levels], ["z"])

"""
Regular check-ups for one calendar arm, as a `Design` (same filters as `load_calendar` in Python).

`arms` is a list of (stage, sampling) pairs to pool, e.g. `[(1,"FF"),(2,"pi")]` for Case 3 (S1 + S2b); it
defaults to the single arm `(stage, sampling)`. `soc_max` drops rows with storage SoC above it (Stroebl et al.
2026 fit the published model on SoC <= 0.8).

`reference` sets the capacity and time origin:
  :first_cu  Q_rel relative to the cell's first regular check-up at time t0; that row is dropped (default; the
             entry test uses a different protocol and reads about 0.8% above the first check-up on average).
  :entry     Q_rel relative to the entry test at 23 degC, time measured from it (t0 = 0), every regular check-up
             kept. This is the convention of Stroebl et al. 2026 (their virtual schedule starts at t = 0 with the
             first check-up at day 35) and the one that reproduces their Table D.2 estimates.
"""
function load_calendar(path; stage=1, sampling="FF", arms=nothing, soc_max=1.0, reference=:first_cu)
    reference in (:first_cu, :entry) || error("reference must be :first_cu or :entry")
    cap = DataFrame(Parquet2.Dataset(path); copycols=true)
    arms = arms === nothing ? [(stage, sampling)] : arms
    in_arm = [any(a -> cap.stage[i] == a[1] && cap.sampling[i] == a[2], arms) for i in 1:nrow(cap)]
    entry = entry_capacity(cap)
    keep = (cap.type .== "k") .& in_arm .&
           in.(cap.kind, Ref(REGULAR)) .& (cap.n_dis_rows .> 0) .& (round.(cap.soc_max_tp; digits=2) .<= soc_max) .&
           isfinite.(coalesce.(cap.days, NaN))
    d = cap[keep, :]
    sort!(d, [:cell_id, :days])
    t = Float64.(d.days) ./ 365.25
    if reference == :entry
        q0 = [get(entry, c, NaN) for c in d.cell_id]
        t0 = zeros(length(t))
        use = (t .> 0) .& isfinite.(q0)
    else
        # Q_rel and t0 come from each cell's first regular check-up; that row carries no information and is dropped
        first_idx = Dict{String,Int}()
        for (i, c) in enumerate(d.cell_id)
            haskey(first_idx, c) || (first_idx[c] = i)
        end
        q0 = [d.Q_Ah[first_idx[c]] for c in d.cell_id]
        t0 = [d.days[first_idx[c]] for c in d.cell_id] ./ 365.25
        use = t .> t0
    end
    d, q0, t, t0 = d[use, :], q0[use], t[use], t0[use]

    soc = round.(d.soc_max_tp; digits=2)
    levels = sort(filter(!=(SOC_REF), unique(soc)))
    cond_label = string.(Int.(d.amb_temp_tp)) .* "C/" .* [string(round(s; digits=2)) for s in soc]
    # condition labels sorted like the Python "{:.2f}" labels (temperature first, then SoC numerically)
    key = sort(unique(zip(Int.(d.amb_temp_tp), soc)))
    conds = [string(T) * "C/" * string(s) for (T, s) in key]
    cell_ids = sort(unique(d.cell_id))
    return Design(d.Q_Ah ./ q0, t, t0, 1 ./ (d.amb_temp_tp .+ 273.15) .- 1 / T_REF,
                  [s == SOC_REF ? 0 : findfirst(==(s), levels) for s in soc],
                  [searchsortedfirst(cell_ids, c) for c in d.cell_id],
                  [findfirst(==(c), conds) for c in cond_label],
                  levels, cell_ids, conds, Float64.(soc))
end

"""Capacity (Ah) of each cell's entry test at 23 degC, keyed by cell_id."""
function entry_capacity(cap)
    out = Dict{String,Float64}()
    for i in 1:nrow(cap)
        if cap.kind[i] == ENTRY_KIND && cap.n_dis_rows[i] > 0 && !haskey(out, cap.cell_id[i])
            out[cap.cell_id[i]] = cap.Q_Ah[i]
        end
    end
    return out
end

"""t^z - t0^z, with the t0 = 0 case handled explicitly (0^z has an undefined derivative in z under ForwardDiff)."""
powdiff(t, t0, z) = t0 > 0 ? t^z - t0^z : t^z

"""Fade 1 - Q_rel predicted by the model (generic over the element type, so ForwardDiff can differentiate it)."""
function fade(theta::AbstractVector{T}, D::Design) where {T}
    z = theta[end]
    out = Vector{T}(undef, length(D.y))
    for i in eachindex(out)
        lr = theta[1] - theta[2] * 1e3 / R_GAS * D.arr[i] + (D.lvl[i] == 0 ? zero(T) : theta[2 + D.lvl[i]])
        out[i] = exp(lr) * powdiff(D.t[i], D.t0[i], z)
    end
    return out
end

"""Saturated model: one free log rate per condition, shared exponent z. theta = [log_k_cond..., z]."""
function fade_saturated(theta::AbstractVector{T}, D::Design) where {T}
    z = theta[end]
    return [exp(theta[D.cond[i]]) * powdiff(D.t[i], D.t0[i], z) for i in eachindex(D.y)]
end

"""
Saturated model with the rate itself as the parameter: theta = [k_cond..., z]. Unlike `fade_saturated` (log
rate), a condition whose cells show zero or negative loss is representable; under the entry-test reference the
5% SoC conditions at 10 and 23 degC have negative mean loss.
"""
function fade_saturated_lin(theta::AbstractVector{T}, D) where {T}
    z = theta[end]
    return [theta[D.cond[i]] * powdiff(D.t[i], D.t0[i], z) for i in eachindex(D.y)]
end

"""Jacobian of the fade (n x p) at theta."""
nls_jacobian(D, theta; model=fade) = ForwardDiff.jacobian(th -> model(th, D), theta)

"""Fisher information of the NLS problem at theta for iid noise with variance sigma2: J'J / sigma2."""
function fim(D, theta; model=fade, sigma2=1.0)
    J = nls_jacobian(D, theta; model=model)
    return (J' * J) ./ sigma2
end

"""
Nonlinear least squares (Levenberg-Marquardt); returns estimate, Fisher (Gauss-Newton) covariance, RSS, n, p.
`model(theta, D)` gives the predicted fade (default: per-SoC-level model).
"""
function fit_nls(D, theta0; maxit=200, model=fade)
    yf = 1 .- D.y
    res(th) = yf .- model(th, D)
    th = float.(theta0)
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
                accepted = true
                if rss_old - rss < 1e-13 * rss
                    accepted = false     # converged
                end
                break
            end
            lambda *= 4
        end
        accepted || break
    end
    n, p = length(r), length(th)
    J = ForwardDiff.jacobian(res, th)
    JtJ = J' * J
    # a rate driven to zero gives an exactly singular J'J; fall back to the pseudo-inverse so the fit is still returned
    cov = (rss / (n - p)) * (try inv(JtJ) catch; pinv(JtJ) end)
    return (theta=th, cov=cov, rss=rss, n=n, p=p, resid=r, J=J)
end

# Gauss-Hermite nodes and weights (Golub-Welsch); weights sum to sqrt(pi)
function gauss_hermite(m)
    J = SymTridiagonal(zeros(m), [sqrt(i / 2) for i in 1:m-1])
    e = eigen(J)
    return e.values, sqrt(pi) .* e.vectors[1, :] .^ 2
end

const LOG_SIGMA_BOUNDS = (log(1e-5), log(0.05))
const LOG_TAU_BOUNDS = (log(1e-3), log(3.0))

"""
Negative marginal log-likelihood; cell effect b ~ N(0, tau^2) on log k, integrated by adaptive Gauss-Hermite.

The data are far more informative about b than the prior (likelihood width ~ sigma / (fade sqrt(n)) << tau), so the
nodes are centred at each cell's posterior mode and scaled by its curvature. log sigma and log tau are confined to
a box by a quadratic penalty so that a degenerate fit (tau -> inf, sigma -> 0) cannot run away.
"""
function marginal_nll(par, D, x, w, model=fade)
    p = length(par) - 2
    ls, lt = par[p+1], par[p+2]
    pen = 1e4 * (max(0.0, ls - LOG_SIGMA_BOUNDS[2])^2 + max(0.0, LOG_SIGMA_BOUNDS[1] - ls)^2 +
                 max(0.0, lt - LOG_TAU_BOUNDS[2])^2 + max(0.0, LOG_TAU_BOUNDS[1] - lt)^2)
    sigma = exp(clamp(ls, LOG_SIGMA_BOUNDS...))
    tau = exp(clamp(lt, LOG_TAU_BOUNDS...))
    f = model(par[1:p], D)
    yf = 1 .- D.y
    nc = length(D.cell_ids)
    n = length(f)

    # Per-cell posterior mode by Fisher scoring (Gauss-Newton curvature is always negative, so it cannot blow up)
    b = zeros(nc)
    g = zeros(nc)
    info = zeros(nc)
    for _ in 1:100
        fill!(g, 0.0); fill!(info, 0.0)
        for i in 1:n
            c = D.cell[i]
            u = f[i] * exp(b[c])
            g[c] += (yf[i] - u) * u / sigma^2
            info[c] += u^2 / sigma^2
        end
        maxstep = 0.0
        for c in 1:nc
            step = clamp((g[c] - b[c] / tau^2) / (info[c] + 1 / tau^2), -0.5, 0.5)
            b[c] += step
            maxstep = max(maxstep, abs(step))
        end
        maxstep < 1e-10 && break
    end
    fill!(info, 0.0)
    for i in 1:n
        info[D.cell[i]] += (f[i] * exp(b[D.cell[i]]))^2 / sigma^2
    end
    s = 1 ./ sqrt.(info .+ 1 / tau^2)

    m = length(x)
    ll = zeros(nc, m)
    for i in 1:n, k in 1:m
        c = D.cell[i]
        u = f[i] * exp(b[c] + sqrt(2) * s[c] * x[k])
        ll[c, k] += -0.5 * ((yf[i] - u) / sigma)^2 - log(sigma) - 0.5 * log(2pi)
    end
    total = 0.0
    a = zeros(m)
    for c in 1:nc
        for k in 1:m
            node = b[c] + sqrt(2) * s[c] * x[k]
            logprior = -0.5 * (node / tau)^2 - log(tau) - 0.5 * log(2pi)
            # int f(b) db ~ sum_k w_k exp(x_k^2) f(m + sqrt2 s x_k) sqrt2 s
            a[k] = ll[c, k] + logprior + log(w[k]) + x[k]^2 + log(sqrt(2) * s[c])
        end
        amax = maximum(a)
        total += amax + log(sum(exp.(a .- amax)))
    end
    return -total + pen
end

function num_hessian(f, x; h=1e-4)
    p = length(x)
    H = zeros(p, p)
    step = h .* max.(1.0, abs.(x))
    E = Matrix(1.0I, p, p)
    for i in 1:p, j in i:p
        ei, ej = E[:, i] .* step[i], E[:, j] .* step[j]
        H[i, j] = H[j, i] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * step[i] * step[j])
    end
    return H
end

"""
Nonlinear mixed model with a cell-level random effect on log k (Gaussian noise, ML).

Returns fixed-effect estimates with inverse-Hessian SEs, sigma, tau, and the maximized log-likelihood.
"""
function fit_mixed(D, theta0; tau0=0.1, n_gh=15, model=fade)
    x, w = gauss_hermite(n_gh)
    f = par -> marginal_nll(par, D, x, w, model)
    base = fit_nls(D, theta0; model=model)
    x0 = vcat(base.theta, log(sqrt(base.rss / (base.n - base.p))), log(tau0))
    r1 = optimize(f, x0, BFGS(), Optim.Options(g_abstol=1e-6, iterations=500))
    r2 = optimize(f, Optim.minimizer(r1), NelderMead(), Optim.Options(iterations=5000))
    par = Optim.minimizer(r2)
    p = length(theta0)
    se = try
        sqrt.(abs.(diag(inv(num_hessian(f, par)))))[1:p]
    catch
        fill(NaN, p)
    end
    return (theta=par[1:p], se=se, sigma=exp(par[p+1]), tau=exp(par[p+2]), loglik=-Optim.minimum(r2), par=par)
end

"""Resample cells with replacement within each condition and refit; returns the successful draws as a matrix."""
function cluster_bootstrap(D, theta_hat, B, rng; model=fade)
    rows_by_cell = [Int[] for _ in D.cell_ids]
    for (i, c) in enumerate(D.cell) push!(rows_by_cell[c], i) end
    cells_by_cond = [Int[] for _ in D.conds]
    for c in eachindex(rows_by_cell)
        isempty(rows_by_cell[c]) && continue
        push!(cells_by_cond[D.cond[rows_by_cell[c][1]]], c)
    end
    draws = Vector{Vector{Float64}}()
    for _ in 1:B
        rows = Int[]
        for cells in cells_by_cond, _ in cells
            append!(rows, rows_by_cell[rand(rng, cells)])
        end
        try
            push!(draws, fit_nls(subset_rows(D, rows), theta_hat; model=model).theta)
        catch
            continue
        end
    end
    return reduce(hcat, draws)'
end

"""
Resample whole cells with replacement from the pooled set of cells (conditions are not held fixed), and refit.

Unlike `cluster_bootstrap`, which resamples within each condition and so reproduces only within-condition cell
variability, this scheme also carries condition-level lack of fit into the spread of the estimates.
"""
function pooled_cell_bootstrap(D, theta_hat, B, rng; model=fade)
    rows_by_cell = [Int[] for _ in D.cell_ids]
    for (i, c) in enumerate(D.cell) push!(rows_by_cell[c], i) end
    cells = [c for c in eachindex(rows_by_cell) if !isempty(rows_by_cell[c])]
    draws = Vector{Vector{Float64}}()
    for _ in 1:B
        rows = Int[]
        for _ in cells
            append!(rows, rows_by_cell[rand(rng, cells)])
        end
        try
            push!(draws, fit_nls(subset_rows(D, rows), theta_hat; model=model).theta)
        catch
            continue
        end
    end
    return reduce(hcat, draws)'
end

"""Residual bootstrap: fitted values plus residuals resampled iid over all rows (assumes independent errors)."""
function residual_bootstrap(D, theta_hat, resid, B, rng; model=fade)
    fitted_fade = (1 .- D.y) .- resid
    n = length(resid)
    draws = Vector{Vector{Float64}}()
    for _ in 1:B
        ystar = 1 .- (fitted_fade .+ resid[rand(rng, 1:n, n)])
        try
            push!(draws, fit_nls(with_y(D, ystar), theta_hat; model=model).theta)
        catch
            continue
        end
    end
    return reduce(hcat, draws)'
end

"""
Information carried by one cell when a cell-level random effect b ~ N(0, tau2) multiplies its fade.

With F the Jacobian of the cell's fade (r x p) and mu its fade vector, the linearized covariance of the cell's
observations is V = sigma2 I + tau2 mu mu', and by Sherman-Morrison

    F' V^-1 F = (1/sigma2) [ F'F - tau2 / (sigma2 + tau2 |mu|^2) (F'mu)(F'mu)' ].

For tau2 = 0 this is the usual F'F / sigma2. (Eq. (Mcell) of MIHAI/oed_formulation.tex.)
"""
function cell_information(F::AbstractMatrix, mu::AbstractVector, sigma2, tau2)
    G = F' * F
    tau2 == 0 && return G ./ sigma2
    v = F' * mu
    return (G .- (tau2 / (sigma2 + tau2 * dot(mu, mu))) .* (v * v')) ./ sigma2
end

"""Cluster-level information of a design: the sum of `cell_information` over its cells."""
function fim_cluster(D, theta; model=fade, sigma2=1.0, tau2=0.0)
    J = nls_jacobian(D, theta; model=model)
    mu = model(theta, D)
    p = length(theta)
    M = zeros(p, p)
    for c in unique(D.cell)
        rows = findall(==(c), D.cell)
        M .+= cell_information(J[rows, :], mu[rows], sigma2, tau2)
    end
    return M
end

"""
Draw cell effects b_c ~ N(0, tau^2) and noise on the observed design.

`noise` selects the measurement-error law, all scaled to SD `sigma`:
  :normal   iid Gaussian
  :t3       Student t with 3 df (heavy tails, as seen in the cycle arm), scaled to SD sigma
  :hetero   Gaussian with SD growing with the fade, sigma * (1 + hetero_slope * fade / mean(fade))
"""
function simulate(D, theta, sigma, tau, rng; model=fade, noise=:normal, hetero_slope=1.0)
    b = tau .* randn(rng, length(D.cell_ids))
    yf = model(theta, D) .* exp.(b[D.cell])
    n = length(yf)
    eps = if noise == :normal
        sigma .* randn(rng, n)
    elseif noise == :t3
        # t_3 has variance 3, so divide by sqrt(3) to keep SD = sigma
        sigma .* (randn(rng, n) ./ sqrt.(rand_chisq3(rng, n) ./ 3)) ./ sqrt(3)
    elseif noise == :hetero
        scale = 1 .+ hetero_slope .* yf ./ max(mean(yf), 1e-9)
        sigma .* scale .* randn(rng, n) ./ sqrt(mean(scale .^ 2))
    else
        error("unknown noise law $noise")
    end
    return with_y(D, 1 .- yf .+ eps)
end

# chi-square with 3 df as a sum of three squared normals (avoids a Distributions dependency here)
rand_chisq3(rng, n) = [sum(abs2, randn(rng, 3)) for _ in 1:n]

end # module
