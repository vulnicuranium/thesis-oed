# C3 as one convex program: the second-stage design as a semidefinite program (Eq. (main) of
# MIHAI/oed_formulation.tex), solved with JuMP + SCS, in place of the softmax / L-BFGS heuristic.
#
#   minimize    sum_k u_k                                  = tr(M(w)^-1 W),  W = L L'
#   subject to  [ M(w)  L_k ; L_k'  u_k ] >= 0   for each column L_k of L
#               M_aug(w) - kappa E_gamma >= 0              (detectability of one discrepancy parameter)
#               sum(w) = 1,  w >= 0
#   with        M(w) = M0 + N sum_c w_c M_c                (linear in the design weights)
#
# Three things differ from julia/scripts/design_optimizer.jl:
#   1. per-cell information is cluster-level (CalendarModel.cell_information), so repeated check-ups on one cell
#      are not counted as independent; tau and sigma come from the mixed fit of the saturated mean structure;
#   2. the criterion is tr(M^-1 W) with W chosen on purpose: either the paper's parameter-individual target
#      (W = sum of e_k e_k') or a predictive target (W = average over a use distribution of c c', c the gradient
#      of log predicted fade at a use condition and horizon);
#   3. a detectability floor kappa on the information about a discrepancy parameter gamma (an extra term the
#      maintained model lacks) replaces the separate "compromise" and "maximin" formulations. kappa is swept as
#      a fraction rho of the largest achievable value; the price of insurance is Psi(rho) / Psi(0).
#
# All matrices are rescaled to unit diagonal before they reach the solver (the parameters differ in scale by
# many orders of magnitude); reported criterion values are in original units.
#
# Usage (repo root):  julia --project=julia julia/scripts/design_sdp.jl [arm=calendar|cycle|both]
# Outputs in results/c3/: <arm>_sdp_sweep.csv, <arm>_sdp_designs.csv, <arm>_sdp_frontier.png

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Designs
using JuMP, SCS, LinearAlgebra, Statistics, Printf, DataFrames, CSV, CairoMakie

arm = length(ARGS) >= 1 ? ARGS[1] : "both"
OUT = ThesisOED.results_dir("c3")
const RHOS = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]

symm(A) = (A + A') / 2

function new_model()
    m = Model(SCS.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "eps_abs", 1e-7)
    set_optimizer_attribute(m, "eps_rel", 1e-7)
    set_optimizer_attribute(m, "max_iters", 200_000)
    return m
end

"""Affine matrix M0 + N sum_c w_c M_c, rescaled by the diagonal matrix S on both sides."""
scaled_info(w, Ms, M0, N, S) = symm(S * M0 * S) + N * sum(w[c] * symm(S * Ms[c] * S) for c in eachindex(Ms))

"""Diagonal scaling that gives the information of the uniform design a unit diagonal."""
function unit_scaling(Ms, M0, N)
    Mref = M0 + (N / length(Ms)) * sum(Ms)
    return Diagonal(1 ./ sqrt.(diag(Mref))), Mref
end

"""
Largest detectability level: maximize t subject to S_a M_aug(w) S_a - t E >= 0, where E selects the discrepancy
parameter (the last one) and S_a is the unit-diagonal scaling. Returns (t_max, w).
"""
function max_detectability(Ms_aug, M0_aug, N)
    S, _ = unit_scaling(Ms_aug, M0_aug, N)
    q = size(M0_aug, 1)
    E = zeros(q, q); E[q, q] = 1.0
    m = new_model()
    C = length(Ms_aug)
    @variable(m, w[1:C] >= 0)
    @constraint(m, sum(w) == 1)
    @variable(m, t)
    @constraint(m, Symmetric(scaled_info(w, Ms_aug, M0_aug, N, S) - t * E) in PSDCone())
    @objective(m, Max, t)
    optimize!(m)
    return value(t), value.(w)
end

"""
Solve the design SDP. `L` has one criterion vector per column (W = L L'). With `aug = (Ms, M0)` and `t_floor > 0`
the detectability constraint is imposed at level `t_floor` (in the scaled units of `max_detectability`).
Returns (w, Psi in original units, termination status).
"""
function sdp_design(Ms, M0, N, L; aug=nothing, t_floor=0.0)
    S, Mref = unit_scaling(Ms, M0, N)
    ref = tr(inv(Mref) * (L * L'))                 # criterion of the uniform design, used to normalize the objective
    Ls = (S * L) ./ sqrt(ref)
    C, K = length(Ms), size(L, 2)
    m = new_model()
    @variable(m, w[1:C] >= 0)
    @constraint(m, sum(w) == 1)
    @variable(m, u[1:K])
    M = scaled_info(w, Ms, M0, N, S)
    for k in 1:K
        @constraint(m, Symmetric([M Ls[:, k]; Ls[:, k]' u[k]]) in PSDCone())
    end
    if aug !== nothing && t_floor > 0
        Sa, _ = unit_scaling(aug.Ms, aug.M0, N)
        q = size(aug.M0, 1)
        E = zeros(q, q); E[q, q] = 1.0
        @constraint(m, Symmetric(scaled_info(w, aug.Ms, aug.M0, N, Sa) - t_floor * E) in PSDCone())
    end
    @objective(m, Min, sum(u))
    optimize!(m)
    wv = max.(value.(w), 0.0)
    wv ./= sum(wv)
    return wv, criterion(Ms, M0, N, wv, L), string(termination_status(m))
end

"""tr(M(w)^-1 L L') in original units, evaluated directly (not read from the solver)."""
criterion(Ms, M0, N, w, L) = tr(inv(symm(M0 + N * sum(w[c] * Ms[c] for c in eachindex(Ms)))) * (L * L'))

"""Information about the discrepancy parameter after profiling out the maintained parameters (Schur complement)."""
function discrepancy_info(Ms_aug, M0_aug, N, w)
    M = symm(M0_aug + N * sum(w[c] * Ms_aug[c] for c in eachindex(Ms_aug)))
    p = size(M, 1) - 1
    return M[end, end] - dot(M[end, 1:p], M[1:p, 1:p] \ M[1:p, end])
end

"""Cluster-level information of one virtual cell at every candidate row of F."""
function candidate_info(F, builder, schedule, model, theta, sigma2, tau2)
    out = Matrix{Float64}[]
    for c in 1:size(F, 1)
        Dv = builder(F[c, :], schedule)
        push!(out, symm(cell_information(nls_jacobian(Dv, theta; model=model), model(theta, Dv), sigma2, tau2)))
    end
    return out
end

"""Gradient of log predicted fade at the end of the schedule for every candidate row (one column per row)."""
function log_fade_gradients(F, builder, schedule, model, theta)
    cols = Vector{Float64}[]
    for c in 1:size(F, 1)
        Dv = builder(F[c, :], schedule)
        g = nls_jacobian(Dv, theta; model=model)[end, :]
        push!(cols, g ./ model(theta, Dv)[end])
    end
    return reduce(hcat, cols)
end

function run_arm(tag, D, model, theta0, names, target, F, labels, builder, time_field, sat_model, sat0, aug_model, N, realized)
    fl = fit_nls(D, theta0; model=model)
    theta = fl.theta
    mm = fit_mixed(D, sat0; model=sat_model)            # tau and sigma from the saturated mean structure
    sigma2, tau2 = mm.sigma^2, mm.tau^2
    @printf("[%s] sigma=%.5f tau=%.4f (saturated mixed fit); N=%d new cells, %d candidates\n", tag, mm.sigma, mm.tau, N, size(F, 1))
    sched = rpt_schedule(D; time=time_field)
    p = length(theta)

    M0 = fim_cluster(D, theta; model=model, sigma2=sigma2, tau2=tau2)
    Ms = candidate_info(F, builder, sched, model, theta, sigma2, tau2)
    M0_naive = fim_cluster(D, theta; model=model, sigma2=sigma2, tau2=0.0)
    Ms_naive = candidate_info(F, builder, sched, model, theta, sigma2, 0.0)
    theta_aug = vcat(theta, 0.0)
    aug = (Ms=candidate_info(F, builder, sched, aug_model, theta_aug, sigma2, tau2),
           M0=fim_cluster(D, theta_aug; model=aug_model, sigma2=sigma2, tau2=tau2))

    # Criterion matrices: the paper's parameter-individual target, and a predictive target (uniform use
    # distribution over the candidate grid, horizon = end of the check-up schedule, relative fade)
    L_pi = zeros(p, length(target))
    for (k, j) in enumerate(target) L_pi[j, k] = 1.0 end
    Gc = log_fade_gradients(F, builder, sched, model, theta)
    W_pred = symm(Gc * Gc' ./ size(F, 1))
    L_pred = Matrix(cholesky(Symmetric(W_pred + 1e-10 * tr(W_pred) * I)).L)

    t_max, w_det = max_detectability(aug.Ms, aug.M0, N)
    @printf("[%s] largest detectability level (scaled): %.4g\n", tag, t_max)

    sweep = DataFrame(target=String[], rho=Float64[], status=String[], psi=Float64[], price_of_insurance=Float64[],
                      discrepancy_info=Float64[], n_support=Int[], psi_rounded=Float64[])
    designs = DataFrame(candidate=labels)
    for (tname, L) in (("pi", L_pi), ("predictive", L_pred))
        psi0 = NaN
        for rho in RHOS
            w, psi, status = sdp_design(Ms, M0, N, L; aug=aug, t_floor=rho * t_max)
            rho == 0 && (psi0 = psi)
            n = round_design(w, N)
            push!(sweep, (tname, rho, status, psi, psi / psi0, discrepancy_info(aug.Ms, aug.M0, N, w),
                          count(>(1e-3), w), criterion(Ms, M0, N, n ./ N, L)))
            designs[!, @sprintf("%s_rho%.2f_w", tname, rho)] = round.(w; digits=4)
            designs[!, @sprintf("%s_rho%.2f_n", tname, rho)] = n
        end
        # the same target optimized with the naive (row-independent) information, scored with the cluster-level one
        w_naive, _, _ = sdp_design(Ms_naive, M0_naive, N, L)
        loss = criterion(Ms, M0, N, w_naive, L) / psi0
        @printf("[%s, %s] design from naive information costs a factor %.3f in the cluster-level criterion\n", tag, tname, loss)
        push!(sweep, (tname * "_naive_info", 0.0, "scored with cluster information", criterion(Ms, M0, N, w_naive, L), loss,
                      discrepancy_info(aug.Ms, aug.M0, N, w_naive), count(>(1e-3), w_naive), NaN))
        designs[!, tname * "_naive_info_w"] = round.(w_naive; digits=4)
        # the designs that were actually run in stage 2, scored the same way
        for (rname, Dr) in realized
            Mr = fim_cluster(Dr, theta; model=model, sigma2=sigma2, tau2=tau2)
            Mr_aug = fim_cluster(Dr, theta_aug; model=aug_model, sigma2=sigma2, tau2=tau2)
            psi_r = tr(inv(symm(M0 + Mr)) * (L * L'))
            Ma = symm(aug.M0 + Mr_aug)
            s_r = Ma[end, end] - dot(Ma[end, 1:p], Ma[1:p, 1:p] \ Ma[1:p, end])
            push!(sweep, (tname * "_realized_" * rname, NaN, @sprintf("%d cells", length(Dr.cell_ids)), psi_r, psi_r / psi0, s_r,
                          length(Dr.conds), NaN))
        end
    end
    CSV.write(joinpath(OUT, tag * "_sdp_sweep.csv"), sweep)
    keep = [any(designs[i, j] != 0 for j in 2:ncol(designs)) for i in 1:nrow(designs)]
    CSV.write(joinpath(OUT, tag * "_sdp_designs.csv"), designs[keep, :])
    println(sweep)

    fig = Figure(size=(760, 460))
    ax = Axis(fig[1, 1], xlabel="information about the discrepancy term (Schur complement)",
              ylabel="price of insurance: criterion / criterion at rho = 0",
              title="$(tag): efficiency vs detectability of model error")
    for tname in ("pi", "predictive")
        s = sweep[sweep.target .== tname, :]
        scatterlines!(ax, s.discrepancy_info, s.price_of_insurance; label=tname)
    end
    axislegend(ax; position=:lt)
    save(joinpath(OUT, tag * "_sdp_frontier.png"), fig; px_per_unit=2)
end

if arm in ("calendar", "both")
    PQ = ThesisOED.PARQUET
    Dcal = load_calendar(PQ; stage=1, sampling="FF", soc_max=0.8, reference=:entry)
    F, labels = calendar_candidates(temps=[10.0, 17.5, 23.0, 30.0, 37.5, 45.0], socs=[0.05, 0.2, 0.35, 0.5, 0.65, 0.8])
    builder = (row, s) -> cell_design_calendar(row[1], row[2], s; levels=Dcal.levels)
    realized = [("S2a_grid", load_calendar(PQ; stage=2, sampling="FF", soc_max=0.8, reference=:entry)),
                ("S2b_piOED", load_calendar(PQ; stage=2, sampling="pi", soc_max=0.8, reference=:entry))]
    run_arm("calendar", Dcal, fade_cal_pub, [log(0.02), 4000.0, 1.2, 0.6], cal_pub_names(), [2], F, labels, builder, :t,
            fade_saturated_lin, vcat(fill(0.02, length(Dcal.conds)), 0.6), fade_cal_pub_q, 12, realized)
end

if arm in ("cycle", "both")
    PQ = ThesisOED.PARQUET
    Dcyc = load_cycle(PQ; stage=1, sampling="cLH", reference=:entry)
    F, labels = cycle_candidates()
    realized = [("S2a_cLH", load_cycle(PQ; stage=2, sampling="cLH", reference=:entry)),
                ("S2b_piOED", load_cycle(PQ; stage=2, sampling="pi", reference=:entry))]
    run_arm("cycle", Dcyc, fade_cyc_pub, [log(0.03), 2500.0, 1.0, 0.0, -0.05, 0.1, 0.6], cyc_pub_names(), [4, 5], F, labels,
            cell_design_cycle, :efc, fade_cyc_saturated, vcat(fill(log(0.03), length(Dcyc.conds)), 0.6), fade_cyc_inter, 36,
            realized)
end
