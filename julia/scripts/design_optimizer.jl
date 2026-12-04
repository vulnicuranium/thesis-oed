# C3: robust and compromise designs for the calendar and cycle sub-studies, computed from stage-1 data only.
#
# For each arm the script fits the published Stroebl model to S1, takes the S1 Fisher information as prior
# information M0, and then allocates N new cells over a candidate grid under several criteria:
#   pi       parameter-individual OED for the paper's target (theta0 calendar; theta2 + theta3 cycle)
#   D        D-optimal
#   bayes    Bayesian pi criterion averaged over S1 cluster-bootstrap draws
#   maximin  worst-case relative inefficiency over a model family (published form plus plausible alternatives)
#   comp_r   compromise: a fraction r of cells reserved for a validation allocation spread over the grid
# Every design is scored by (a) predicted SDs under the nominal model, (b) worst case over the family, and
# (c) a simulation of S1 + design under each family member as truth, refitting the published model.
#
# Usage (repo root):  julia -t auto --project=julia julia/scripts/design_optimizer.jl [arm=calendar|cycle|both] [reps=200] [B_prior=200]
# Outputs in results/c3/: <arm>_designs.csv, <arm>_allocations.csv, <arm>_frontier.csv, <arm>_frontier.png,
#                         <arm>_simulation.csv

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Designs, .ThesisOED.Inference
using Random, Statistics, LinearAlgebra, Printf, DataFrames, CSV, CairoMakie

arm = length(ARGS) >= 1 ? ARGS[1] : "both"
reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200
B_prior = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 200
OUT = ThesisOED.results_dir("c3")
const COMP_FRACTIONS = [0.1, 0.2, 0.3, 0.4, 0.5]

# ---------------------------------------------------------------- generic driver

"""
Run the full design study for one arm.

`spec` carries: D (S1 design), model, theta0 (start), names, target (parameter indices for pi), F (candidates),
labels, schedule, builder (virtual cell), kind (:calendar | :cycle), N (new cells), family (vector of
(name, model, theta0) alternatives, the first being the published model), valid_alloc (validation allocation
with sum 1, over candidates).
"""
function run_arm(spec, tag)
    D, model, names, target, F, labels, N = spec.D, spec.model, spec.names, spec.target, spec.F, spec.labels, spec.N
    C = size(F, 1)
    fl = fit_nls(D, spec.theta0; model=model)
    sigma2 = fl.rss / (fl.n - fl.p)
    theta = fl.theta
    @printf("[%s] S1 fit: n=%d p=%d sigma=%.5f\n", tag, fl.n, fl.p, sqrt(sigma2))
    for (nm, v, s) in zip(names, theta, sqrt.(diag(fl.cov)))
        @printf("    %-14s %10.4f  (Fisher SE %.4f)\n", nm, v, s)
    end
    M0 = fim(D, theta; model=model, sigma2=sigma2)
    Ms = per_cell_info(F, spec.builder, spec.schedule, model, theta, sigma2)
    crit_target = M -> crit_pi(M, target)

    designs = Dict{String,Vector{Int}}()
    # pi-OED and D-optimal
    w, _ = optimize_weights(Ms, M0, N, crit_target)
    designs["pi"], _ = exchange_improve(round_design(w, N), Ms, M0, crit_target)
    w, _ = optimize_weights(Ms, M0, N, crit_D)
    designs["D"], _ = exchange_improve(round_design(w, N), Ms, M0, crit_D)

    # Bayesian pi: prior = S1 cluster-bootstrap draws of theta
    rng = Xoshiro(7)
    draws = cluster_bootstrap(D, theta, B_prior, rng; model=model)
    Ms_draws = [per_cell_info(F, spec.builder, spec.schedule, model, draws[b, :], sigma2) for b in 1:size(draws, 1)]
    M0_draws = [fim(D, draws[b, :]; model=model, sigma2=sigma2) for b in 1:size(draws, 1)]
    w, _ = optimize_bayesian(Ms_draws, M0_draws, N, crit_target)
    designs["bayes"] = round_design(w, N)

    # Model family for maximin: each member fitted to S1, scored by its own target criterion
    family = []
    for (fname, fmodel, ftheta0, ftarget) in spec.family
        ffl = fit_nls(D, ftheta0; model=fmodel)
        fs2 = ffl.rss / (ffl.n - ffl.p)
        fM0 = fim(D, ffl.theta; model=fmodel, sigma2=fs2)
        fMs = per_cell_info(F, spec.builder, spec.schedule, fmodel, ffl.theta, fs2)
        fcrit = M -> crit_pi(M, ftarget)
        fw, fbest = optimize_weights(fMs, fM0, N, fcrit)
        push!(family, (name=fname, Ms=fMs, M0=fM0, crit=fcrit, best=fbest, model=fmodel, theta=ffl.theta, sigma2=fs2))
        @printf("    family member %-12s: own optimum crit=%.4g\n", fname, fbest)
    end
    w, worst = optimize_maximin(family, N)
    designs["maximin"] = round_design(w, N)
    @printf("    maximin worst-case ratio (continuous): %.3f\n", worst)

    # Compromise designs: reserve a fraction of cells for the validation allocation, optimize the rest for pi
    for r in COMP_FRACTIONS
        n_fixed = round_design(spec.valid_alloc, round(Int, r * N))
        n_free = N - sum(n_fixed)
        w, _ = optimize_weights(Ms, M0, n_free, crit_target; fixed=n_fixed)
        designs[@sprintf("comp_%.1f", r)] = n_fixed .+ round_design(w, n_free)
    end
    # Reference non-optimized designs: validation allocation alone, and an LHS-like allocation
    designs["uniform"] = round_design(spec.valid_alloc, N)
    nl = lhs_allocation(F, min(C, max(1, N ÷ 3)), 3, Xoshiro(3))
    designs["lhs"] = round_design(nl ./ sum(nl), N)

    # Score every design
    order = ["pi", "D", "bayes", "maximin", [@sprintf("comp_%.1f", r) for r in COMP_FRACTIONS]..., "uniform", "lhs"]
    sd_pi_best = predicted_sd(information(M0, Ms, designs["pi"]))
    rows = DataFrame()
    alloc = DataFrame(candidate=labels)
    for key in order
        n = designs[key]
        M = information(M0, Ms, n)
        sd = predicted_sd(M)
        ratios = [f.crit(information(f.M0, f.Ms, n)) / f.best for f in family]
        row = Dict{String,Any}("design" => key, "n_conditions" => count(>(0), n),
                               "target_var_ratio_vs_pi" => crit_target(M) / crit_target(information(M0, Ms, designs["pi"])),
                               "D_eff_vs_D" => exp((crit_D(information(M0, Ms, designs["D"])) - crit_D(M)) / size(M, 1)),
                               "worst_family_ratio" => maximum(ratios))
        for (j, nm) in enumerate(names)
            row["sd_" * nm] = sd[j]
        end
        for (f, rr) in zip(family, ratios)
            row["ratio_" * f.name] = rr
        end
        push!(rows, row; cols=:union)
        alloc[!, key] = n
    end
    CSV.write(joinpath(OUT, tag * "_designs.csv"), rows)
    CSV.write(joinpath(OUT, tag * "_allocations.csv"), alloc)

    # Efficiency-vs-robustness frontier (compromise sweep plus the named designs)
    fr = DataFrame(design=String[], efficiency_loss=Float64[], worst_family_ratio=Float64[])
    for key in order
        push!(fr, (key, rows[rows.design .== key, :target_var_ratio_vs_pi][1], rows[rows.design .== key, :worst_family_ratio][1]))
    end
    CSV.write(joinpath(OUT, tag * "_frontier.csv"), fr)
    fig = Figure(size=(720, 480))
    ax = Axis(fig[1, 1], xlabel="Price of insurance: target variance / pi-OED target variance",
              ylabel="Worst case over model family: criterion / own optimum",
              title="$(tag): efficiency vs robustness of candidate second-stage designs")
    scatter!(ax, fr.efficiency_loss, fr.worst_family_ratio, markersize=12)
    text!(ax, fr.efficiency_loss, fr.worst_family_ratio; text=fr.design, align=(:left, :bottom), offset=(4, 4), fontsize=11)
    save(joinpath(OUT, tag * "_frontier.png"), fig; px_per_unit=2)

    # Counterfactual simulation: S1 + design generated under each family member as truth, published model refitted
    sim = DataFrame(design=String[], truth=String[], param=String[], sd_est=Float64[], mean_fisher_se=Float64[],
                    bias=Float64[])
    for key in order
        D2 = design_from_allocation(F, designs[key], spec.schedule; kind=spec.kind, levels=spec.levels)
        for f in family
            # truth for the new cells under the family member; S1 rows are kept at their observed values
            ests = Vector{Vector{Float64}}()
            ses = Vector{Vector{Float64}}()
            Threads.@threads for i in 1:reps
                rng_i = Xoshiro(10_000 + i)
                d2 = simulate(D2, f.theta, sqrt(f.sigma2), 0.0, rng_i; model=f.model)
                Dall = spec.vcat_fn(D, d2)
                try
                    r = fit_nls(Dall, theta; model=model)
                    lock(LOCK) do
                        push!(ests, r.theta); push!(ses, sqrt.(diag(r.cov)))
                    end
                catch
                end
            end
            isempty(ests) && continue
            E = reduce(hcat, ests)'
            S = reduce(hcat, ses)'
            for (j, nm) in enumerate(names)
                push!(sim, (key, f.name, nm, std(E[:, j]), mean(S[:, j]), mean(E[:, j]) - theta[j]))
            end
        end
    end
    CSV.write(joinpath(OUT, tag * "_simulation.csv"), sim)
    @printf("[%s] wrote designs, allocations, frontier, simulation to %s\n", tag, OUT)
end

const LOCK = ReentrantLock()

# ---------------------------------------------------------------- concatenating observed and virtual designs

function cat_calendar(A::CalendarModel.Design, B::CalendarModel.Design)
    nc = length(A.cell_ids); nk = length(A.conds)
    CalendarModel.Design(vcat(A.y, B.y), vcat(A.t, B.t), vcat(A.t0, B.t0), vcat(A.arr, B.arr), vcat(A.lvl, B.lvl),
                         vcat(A.cell, B.cell .+ nc), vcat(A.cond, B.cond .+ nk), A.levels,
                         vcat(A.cell_ids, "new_" .* B.cell_ids), vcat(A.conds, "new_" .* B.conds),
                         vcat(A.socv, B.socv))
end

function cat_cycle(A::CycleDesign, B::CycleDesign)
    nc = length(A.cell_ids); nk = length(A.conds)
    CycleDesign(vcat(A.y, B.y), vcat(A.efc, B.efc), vcat(A.efc0, B.efc0), vcat(A.arr, B.arr), vcat(A.soc, B.soc),
                vcat(A.cch, B.cch), vcat(A.cdch, B.cdch), vcat(A.dod, B.dod), vcat(A.cell, B.cell .+ nc),
                vcat(A.cond, B.cond .+ nk), vcat(A.cell_ids, "new_" .* B.cell_ids), vcat(A.conds, "new_" .* B.conds),
                vcat(A.factors, B.factors))
end

# ---------------------------------------------------------------- calendar arm

if arm in ("calendar", "both")
    # Published model is monotone in SoC, so SoC 1.0 is excluded as in Stroebl et al. 2026 (Sec. 3.1)
    Dcal = load_calendar(ThesisOED.PARQUET; stage=1, sampling="FF", soc_max=0.8)
    F, labels = calendar_candidates(temps=[10.0, 17.5, 23.0, 30.0, 37.5, 45.0], socs=[0.05, 0.2, 0.35, 0.5, 0.65, 0.8])
    sched = rpt_schedule(Dcal; time=:t)
    th0 = [log(0.05), 4000.0, 1.2, 0.6]
    # Validation allocation: the five FF levels at the three chamber temperatures, equal weight
    valid = [ (F[c, 1] in (10.0, 23.0, 45.0) && F[c, 2] in (0.05, 0.2, 0.5, 0.8)) ? 1.0 : 0.0 for c in 1:size(F, 1)]
    spec = (D=Dcal, model=fade_cal_pub, theta0=th0, names=cal_pub_names(), target=[2], F=F, labels=labels,
            schedule=sched, builder=(row, s) -> cell_design_calendar(row[1], row[2], s; levels=Dcal.levels),
            kind=:calendar, levels=Dcal.levels, N=16, valid_alloc=valid ./ sum(valid), vcat_fn=cat_calendar,
            family=[("published", fade_cal_pub, th0, [2]),
                    ("quadratic_soc", fade_cal_pub_q, vcat(th0, 0.0), [2]),
                    ("soc_dep_Ea", fade_cal_pub_ea, vcat(th0, 0.0), [2])])
    run_arm(spec, "calendar")
end

# ---------------------------------------------------------------- cycle arm

if arm in ("cycle", "both")
    Dcyc = load_cycle(ThesisOED.PARQUET; stage=1, sampling="cLH")
    F, labels = cycle_candidates()
    sched = rpt_schedule(Dcyc; time=:efc)
    th0 = [log(0.03), 1300.0, 1.0, 0.2, 0.1, 1.0, 0.6]
    valid = ones(size(F, 1))
    spec = (D=Dcyc, model=fade_cyc_pub, theta0=th0, names=cyc_pub_names(), target=[4, 5], F=F, labels=labels,
            schedule=sched, builder=cell_design_cycle, kind=:cycle, levels=nothing, N=36,
            valid_alloc=valid ./ sum(valid), vcat_fn=cat_cycle,
            family=[("published", fade_cyc_pub, th0, [4, 5]),
                    ("crate_x_temp", fade_cyc_inter, vcat(th0, 0.0), [4, 5])])
    run_arm(spec, "cycle")
end
