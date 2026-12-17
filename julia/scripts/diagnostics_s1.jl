# C1: pre-hoc admissibility diagnostics D1-D3 computed from stage-1 data only, for both sub-studies.
#
#   D1 identifiability   eigen-spectrum of the Fisher information in relative coordinates (J scaled by |theta|),
#                        condition number, sloppiness (log10 lambda_max / lambda_min), each parameter's share of
#                        variance along the sloppiest direction, and the FIM relative SD (Stroebl Figs. 4 and 6).
#   D2 adequacy          lack-of-fit F test against the saturated (free rate per condition) model; R2_adj, RMSE,
#                        MAE (Stroebl Table 1); LOCO comparison with the reduced cycle model (Eq. 23); support
#                        of the realized S2b pi-OED points by S1: nearest S1 condition in normalized factor space,
#                        number of S1 conditions within radius 0.25, and the prediction leverage at the end of
#                        the schedule relative to the largest S1 leverage.
#   D3 noise             Shapiro-Wilk on standardized residuals, skewness and excess kurtosis, |residual| vs fitted
#                        fade regression (heteroskedasticity), and per-condition SD vs mean fade.
#
# Predictions are stated here as code comments and must be written down before S2 outcomes are compared:
#   calendar: D1 benign (target theta0 not in the sloppy direction), D2 moderate (lack of fit present but S2b
#             points interior), D3 benign -> gain expected.   cycle: D1 target parameters in sloppy directions,
#             D2 S2b points at an untested corner with high leverage, D3 heavy tails -> no gain expected.
#
# Usage (repo root): julia --project=julia julia/scripts/diagnostics_s1.jl
# Outputs in results/c1/: d1_spectra.csv, d1_parameters.csv, d2_fit_stats.csv, d2_support.csv, d3_noise.csv,
#                         d4_cluster_ratio.csv,
#                         fig_c1_spectra.png, fig_c1_support.png

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Designs, .ThesisOED.Inference
using LinearAlgebra, Statistics, Printf, DataFrames, CSV, CairoMakie, HypothesisTests, StatsBase, Distributions

OUT = ThesisOED.results_dir("c1")
PQ = ThesisOED.PARQUET

# ---------------------------------------------------------------- helpers

"""Relative-coordinate Fisher information: columns of J scaled by |theta_j| (log-parameter sensitivities)."""
function relative_fim(J, theta, sigma2)
    S = Diagonal(max.(abs.(theta), 1e-12))
    return Symmetric((J * S)' * (J * S) ./ sigma2)
end

"""
D1 table for one fitted model.

Two coordinate systems are reported, because the sloppiness spectrum depends on how parameters are scaled:
  relative     columns of J scaled by |theta_j| (not meaningful for a parameter already on a log scale, or
               near zero);
  correlation  columns scaled by the Fisher SD of each parameter, so the information matrix becomes the inverse
               correlation matrix; invariant to any rescaling or monotone reparameterization of single
               parameters (to first order), including theta -> 1/theta.
`vif` is the variance inflation factor C_jj * M_jj >= 1: how much the variance of parameter j is inflated by
having to estimate the others. It is the scale-free identifiability number.
"""
function d1_table(tag, names, J, theta, sigma2)
    Mr = relative_fim(J, theta, sigma2)
    e = eigen(Mr)
    lam, V = e.values, e.vectors               # ascending
    kmin = 1
    Minv = inv(Mr)
    # correlation coordinates
    M = Symmetric(J' * J ./ sigma2)
    C = inv(M)
    sd = sqrt.(diag(C))
    Mc = Symmetric(Diagonal(sd) * M * Diagonal(sd))
    ec = eigen(Mc)
    lamc, Vc = ec.values, ec.vectors
    spectra = DataFrame(model=tag, k=1:length(lam), log10_eigenvalue=log10.(max.(lam, 1e-300)),
                        log10_rel_to_max=log10.(max.(lam, 1e-300) ./ lam[end]),
                        log10_rel_to_max_corr=log10.(max.(lamc, 1e-300) ./ lamc[end]))
    rows = DataFrame(model=String[], param=String[], estimate=Float64[], fim_rel_sd=Float64[],
                     share_sloppiest_direction=Float64[], loading_on_sloppiest=Float64[],
                     share_sloppiest_corr=Float64[], vif=Float64[])
    for j in eachindex(names)
        var_j = Minv[j, j]
        contrib = [V[j, k]^2 / lam[k] for k in eachindex(lam)]
        contrib_c = [Vc[j, k]^2 / lamc[k] for k in eachindex(lamc)]
        push!(rows, (tag, names[j], theta[j], sqrt(var_j), contrib[kmin] / sum(contrib), V[j, kmin]^2,
                     contrib_c[kmin] / sum(contrib_c), C[j, j] * M[j, j]))
    end
    @printf("[%s] sloppiness log10(lmax/lmin): relative coordinates %.2f, correlation coordinates %.2f\n", tag,
            log10(lam[end] / lam[1]), log10(lamc[end] / lamc[1]))
    return spectra, rows
end

function fit_stats(tag, fl, fsat)
    n, p = fl.n, fl.p
    rss, rss_sat = fl.rss, fsat.rss
    df1, df2 = fsat.p - p, n - fsat.p
    F = ((rss - rss_sat) / df1) / (rss_sat / df2)
    pval = ccdf(FDist(df1, df2), F)
    return (model=tag, n=n, p=p, rmse=sqrt(rss / n), mae=mean(abs.(fl.resid)),
            lof_F=F, lof_df1=df1, lof_df2=df2, lof_p=pval, sat_rmse=sqrt(rss_sat / n))
end

"""Adjusted R2 of the fade predictions against observed fade."""
function r2adj(D, fl)
    yf = 1 .- D.y
    sst = sum(abs2, yf .- mean(yf))
    n, p = fl.n, fl.p
    return 1 - (fl.rss / (n - p)) / (sst / (n - 1))
end

function d3_table(tag, D, fl)
    r = fl.resid
    fhat = (1 .- D.y) .- r
    s = r ./ std(r)
    sw = try
        pvalue(ShapiroWilkTest(s))
    catch
        NaN
    end
    # |r| on fitted fade: slope and t statistic (Glejser-type heteroskedasticity check)
    X = hcat(ones(length(r)), fhat)
    beta = X \ abs.(r)
    res2 = abs.(r) .- X * beta
    se_b = sqrt((sum(abs2, res2) / (length(r) - 2)) * inv(X' * X)[2, 2])
    # per-condition SD of residuals vs mean fade
    conds = unique(D.cond)
    sd_c = [std(r[D.cond .== c]) for c in conds]
    mf_c = [mean(fhat[D.cond .== c]) for c in conds]
    rho = length(conds) >= 3 ? corspearman(mf_c, sd_c) : NaN
    return (model=tag, n=length(r), resid_sd=std(r), shapiro_p=sw, skewness=skewness(r), excess_kurtosis=kurtosis(r),
            abs_resid_slope_on_fade=beta[2], abs_resid_slope_t=beta[2] / se_b, spearman_condsd_vs_fade=rho,
            frac_abs_resid_gt_3sd=mean(abs.(s) .> 3))
end

# ---------------------------------------------------------------- calendar S1

# Published-form fits use the paper's convention (entry-test reference); SoC 1.0 excluded as in the paper
Dc_pub = load_calendar(PQ; stage=1, sampling="FF", soc_max=0.8, reference=:entry)
Dc_all = load_calendar(PQ; stage=1, sampling="FF")
fl_cpub = fit_nls(Dc_pub, [log(0.05), 4000.0, 1.2, 0.6]; model=fade_cal_pub)
fl_csoc = fit_nls(Dc_all, vcat(log(0.02), 30.0, zeros(length(Dc_all.levels)), 0.6))
# rate-scale saturated model: two conditions have negative mean loss under the entry-test reference
fs_cpub = fit_nls(Dc_pub, vcat(fill(0.02, length(Dc_pub.conds)), 0.6); model=fade_saturated_lin)
fs_call = fit_nls(Dc_all, vcat(fill(log(0.02), length(Dc_all.conds)), 0.6); model=fade_saturated)

# ---------------------------------------------------------------- cycle S1

Dz = load_cycle(PQ; stage=1, sampling="cLH", reference=:entry)
th_z0 = [log(0.03), 1300.0, 1.0, 0.2, 0.1, 1.0, 0.6]
fl_zpub = fit_nls(Dz, th_z0; model=fade_cyc_pub)
fl_zred = fit_nls(Dz, [log(0.03), 1300.0, 1.0, 1.0, 0.6]; model=fade_cyc_reduced)
fs_z = fit_nls(Dz, vcat(fill(log(0.03), length(Dz.conds)), 0.6); model=fade_cyc_saturated)

# ---------------------------------------------------------------- D1

spectra = DataFrame(); d1 = DataFrame()
for (tag, names, fl) in (("calendar_published", cal_pub_names(), fl_cpub), ("calendar_perSoC", param_names(Dc_all), fl_csoc),
                         ("cycle_published", cyc_pub_names(), fl_zpub), ("cycle_reduced", cyc_reduced_names(), fl_zred))
    s2 = fl.rss / (fl.n - fl.p)
    sp, rows = d1_table(tag, names, fl.J, fl.theta, s2)
    append!(spectra, sp); append!(d1, rows)
end
CSV.write(joinpath(OUT, "d1_spectra.csv"), spectra)
CSV.write(joinpath(OUT, "d1_parameters.csv"), d1)

fig = Figure(size=(820, 420))
ax = Axis(fig[1, 1], xlabel="eigenvalue rank (1 = stiffest)", ylabel="log10 eigenvalue / largest",
          title="D1: Fisher-information spectra on S1, relative parameter coordinates")
for tag in unique(spectra.model)
    s = spectra[spectra.model .== tag, :]
    k = length(s.k)
    scatterlines!(ax, k:-1:1, s.log10_rel_to_max; label=tag)
end
axislegend(ax; position=:lb)
save(joinpath(OUT, "fig_c1_spectra.png"), fig; px_per_unit=2)

# ---------------------------------------------------------------- D2: fit statistics and LOCO

d2 = DataFrame([fit_stats("calendar_published", fl_cpub, fs_cpub), fit_stats("calendar_perSoC", fl_csoc, fs_call),
                fit_stats("cycle_published", fl_zpub, fs_z), fit_stats("cycle_reduced", fl_zred, fs_z)])
d2.r2adj = [r2adj(Dc_pub, fl_cpub), r2adj(Dc_all, fl_csoc), r2adj(Dz, fl_zpub), r2adj(Dz, fl_zred)]
# LOCO (Stroebl Table 1): do the current-rate terms explain residuals? MWU on residual distributions, Spearman between them
mwu_p = pvalue(MannWhitneyUTest(fl_zpub.resid, fl_zred.resid))
rho_s = corspearman(fl_zpub.resid, fl_zred.resid)
d2.loco_mwu_p = [NaN, NaN, mwu_p, mwu_p]
d2.loco_spearman = [NaN, NaN, rho_s, rho_s]
# nested F test full vs reduced cycle model (the sharper version of the LOCO comparison)
F_loco = ((fl_zred.rss - fl_zpub.rss) / 2) / (fl_zpub.rss / (fl_zpub.n - fl_zpub.p))
d2.loco_nested_F = [NaN, NaN, F_loco, F_loco]
d2.loco_nested_p = [NaN, NaN, ccdf(FDist(2, fl_zpub.n - fl_zpub.p), F_loco), ccdf(FDist(2, fl_zpub.n - fl_zpub.p), F_loco)]
CSV.write(joinpath(OUT, "d2_fit_stats.csv"), d2)
@printf("cycle published: R2adj=%.4f RMSE=%.4f MAE=%.4f | reduced: R2adj=%.4f | LOCO MWU p=%.3f rho=%.4f nested F p=%.3g\n",
        d2.r2adj[3], d2.rmse[3], d2.mae[3], d2.r2adj[4], mwu_p, rho_s, d2.loco_nested_p[3])

# ---------------------------------------------------------------- D2: support of the S2b pi-OED points by S1

"""Normalized factor coordinates in [0,1]^k from the Stroebl ranges."""
norm_cal(F) = hcat((F[:, 1] .- 10) ./ 35, (F[:, 2] .- 0.05) ./ 0.95)
norm_cyc(F) = hcat((F[:, 1] .- 23) ./ 22, (F[:, 2] .- 0.2) ./ 0.6, (F[:, 3] .- 0.05) ./ 0.95,
                   (F[:, 4] .- 0.05) ./ 1.95, (F[:, 5] .- 0.2) ./ 0.4)

function cond_factors_calendar(D)
    rows = [findfirst(==(c), D.cond) for c in 1:length(D.conds)]
    T = [1 / (D.arr[r] + 1 / CalendarModel.T_REF) - 273.15 for r in rows]
    return hcat(T, D.socv[rows])
end

"""Prediction leverage of the end-of-schedule fade at each condition of `Dnew`, relative to the max over `D1` conditions."""
function leverage_ratio(D1, fl, model, Dnew, builder, schedule)
    JtJinv = inv(fl.J' * fl.J)
    lev(Dv) = (g = CalendarModel.nls_jacobian(Dv, fl.theta; model=model)[end, :]; g' * JtJinv * g)
    F1 = D1 isa CalendarModel.Design ? cond_factors_calendar(D1) : cycle_factors(D1)
    Fn = Dnew isa CalendarModel.Design ? cond_factors_calendar(Dnew) : cycle_factors(Dnew)
    l1 = [lev(builder(F1[c, :], schedule)) for c in 1:size(F1, 1)]
    ln = [lev(builder(Fn[c, :], schedule)) for c in 1:size(Fn, 1)]
    return Fn, ln ./ maximum(l1)
end

support = DataFrame(arm=String[], s2b_condition=String[], min_dist_to_S1=Float64[], n_S1_within_0p25=Int[],
                    leverage_ratio=Float64[])
for (armname, D1, fl, model, loader, normf, builder, sched) in (
        ("calendar", Dc_pub, fl_cpub, fade_cal_pub, () -> load_calendar(PQ; stage=2, sampling="pi", reference=:entry), norm_cal,
         (row, s) -> cell_design_calendar(row[1], row[2], s; levels=Dc_pub.levels), rpt_schedule(Dc_pub; time=:t)),
        ("cycle", Dz, fl_zpub, fade_cyc_pub, () -> load_cycle(PQ; stage=2, sampling="pi", reference=:entry), norm_cyc,
         cell_design_cycle, rpt_schedule(Dz; time=:efc)))
    D2b = try loader() catch e; @warn "no S2b data for $armname: $e"; nothing end
    D2b === nothing && continue
    Fn, lr = leverage_ratio(D1, fl, model, D2b, builder, sched)
    F1 = D1 isa CalendarModel.Design ? cond_factors_calendar(D1) : cycle_factors(D1)
    X1, Xn = normf(F1), normf(Fn)
    for c in 1:size(Xn, 1)
        dists = [norm(Xn[c, :] .- X1[i, :]) for i in 1:size(X1, 1)]
        push!(support, (armname, D2b.conds[c], minimum(dists), count(<=(0.25), dists), lr[c]))
    end
end
CSV.write(joinpath(OUT, "d2_support.csv"), support)

if nrow(support) > 0
    fig = Figure(size=(820, 400))
    ax = Axis(fig[1, 1], xlabel="distance to nearest S1 condition (normalized factor space)",
              ylabel="prediction leverage / max S1 leverage", yscale=log10,
              title="D2 support: where the pi-OED second-stage points sit relative to S1")
    for armname in unique(support.arm)
        s = support[support.arm .== armname, :]
        scatter!(ax, s.min_dist_to_S1, max.(s.leverage_ratio, 1e-3); label=armname, markersize=11)
    end
    hlines!(ax, [1.0]; color=:black, linestyle=:dash)
    axislegend(ax; position=:lt)
    save(joinpath(OUT, "fig_c1_support.png"), fig; px_per_unit=2)
end

# ---------------------------------------------------------------- D4: naive vs cluster-level information

# D4(c) = c' (sum_j G_j / sigma^2)^-1 c  /  c' (sum_j M_j)^-1 c  in (0, 1]: the factor by which the row-level
# Fisher information overstates what is known about a target c once the cell random effect is accounted for
# (Eq. (D4) of MIHAI/oed_formulation.tex). tau is taken from two mixed fits, because the two differ by a large
# factor: the model's own mixed fit (tau absorbs condition-level misfit) and the saturated mean structure
# (tau is cell-to-cell variation only). The second is the calibration to trust.
d4 = DataFrame(arm=String[], tau_source=String[], sigma=Float64[], tau=Float64[], param=String[], D4=Float64[])
for (armname, D, fl, model, names, sat_model, sat0, targets) in (
        ("calendar", Dc_pub, fl_cpub, fade_cal_pub, cal_pub_names(), fade_saturated_lin, fs_cpub.theta, [2]),
        ("cycle", Dz, fl_zpub, fade_cyc_pub, cyc_pub_names(), fade_cyc_saturated, fs_z.theta, [4, 5]))
    for (src, mm) in (("own model", fit_mixed(D, fl.theta; model=model)), ("saturated", fit_mixed(D, sat0; model=sat_model)))
        naive = inv(fim_cluster(D, fl.theta; model=model, sigma2=mm.sigma^2, tau2=0.0))
        clust = inv(fim_cluster(D, fl.theta; model=model, sigma2=mm.sigma^2, tau2=mm.tau^2))
        for j in eachindex(names)
            push!(d4, (armname, src, mm.sigma, mm.tau, names[j] * (j in targets ? " (OED target)" : ""), naive[j, j] / clust[j, j]))
        end
        @printf("[D4 %s, tau from %s] sigma=%.5f tau=%.4f\n", armname, src, mm.sigma, mm.tau)
    end
end
CSV.write(joinpath(OUT, "d4_cluster_ratio.csv"), d4)
println(d4)

# ---------------------------------------------------------------- D3

d3 = DataFrame([d3_table("calendar_published", Dc_pub, fl_cpub), d3_table("calendar_perSoC", Dc_all, fl_csoc),
                d3_table("cycle_published", Dz, fl_zpub), d3_table("cycle_saturated", Dz, fs_z)])
CSV.write(joinpath(OUT, "d3_noise.csv"), d3)
println(d3)
println("wrote C1 diagnostics to ", OUT)
