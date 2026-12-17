# C2: coverage of nominal 95% intervals over a grid of design x cells-per-condition x noise x heterogeneity,
# extending julia/simulate_coverage.jl (which covers the observed S1 design only) with
#   * profile-likelihood, cluster-robust sandwich and wild-cluster-bootstrap intervals,
#   * designs other than the observed one (LHS-like, pi-OED-concentrated, D-optimal) on the same RPT schedule,
#   * 1, 2, 3 and 6 cells per condition,
#   * Gaussian, heteroskedastic and t(3) measurement noise, with and without a cell random effect,
#   * the cycle arm (published model on the observed S1 cLH design).
#
# Truth for the calendar arm: the per-SoC-level mixed fit of S1 (well-specified scenario; the misspecified
# scenario stays in simulate_coverage.jl). Truth for the cycle arm: the published-model NLS fit of S1 with a
# cell effect of tau_cyc on log k.
#
# Usage (repo root):
#   julia -t auto --project=julia julia/scripts/coverage_grid.jl [arm=calendar|cycle] [reps=300] [B=300] [quick=0|1]
# quick=1 runs a reduced grid (for checking the pipeline). Output: results/c2/coverage_grid_<arm>.parquet,
# one row per (scenario, replicate, parameter) with every interval's endpoints; summarize_coverage.jl reads it.

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Designs, .ThesisOED.Inference
using Random, Statistics, LinearAlgebra, Printf, DataFrames, Parquet2

arm = length(ARGS) >= 1 ? ARGS[1] : "calendar"
reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 300
B = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 300
quick = length(ARGS) >= 4 && ARGS[4] == "1"
OUT = ThesisOED.results_dir("c2")
const LOCK = ReentrantLock()

@printf("arm=%s reps=%d B=%d threads=%d quick=%s\n", arm, reps, B, Threads.nthreads(), quick)

# ---------------------------------------------------------------- scenario grid

if arm == "calendar"
    D = load_calendar(ThesisOED.PARQUET; stage=1, sampling="FF")
    names = param_names(D)
    model = fade
    x0 = vcat(log(0.02), 30.0, zeros(length(D.levels)), 0.6)
    gen = fit_mixed(D, fit_nls(D, x0).theta)
    theta_star, sigma_gen, tau_gen = gen.theta, gen.sigma, gen.tau
    @printf("truth: sigma=%.5f tau=%.4f\n", sigma_gen, tau_gen)
    sched = rpt_schedule(D; time=:t)
    F, labels = calendar_candidates(temps=[10.0, 23.0, 45.0], socs=[0.05, 0.2, 0.5, 0.8, 1.0])
    # per-cell information at the truth for the optimized designs (one cell per candidate, S1 schedule)
    s2 = sigma_gen^2
    Ms = per_cell_info(F, (row, s) -> cell_design_calendar(row[1], row[2], s; levels=D.levels), sched, model, theta_star, s2)
    M0 = 1e-9 * I(length(theta_star))                        # no prior data: designs are stand-alone
    ncond = length(D.conds)
    # Observed S1 allocation: 11 of the 15 grid points, mapped onto the candidate grid
    obs = zeros(Int, size(F, 1))
    for c in 1:ncond
        rows = findall(==(c), D.cond)
        Tc = round(1 / (D.arr[rows[1]] + 1 / CalendarModel.T_REF) - 273.15; digits=1)
        sc = D.socv[rows[1]]
        k = findfirst(i -> F[i, 1] == Tc && F[i, 2] == sc, 1:size(F, 1))
        k === nothing || (obs[k] = 1)
    end
    w_pi, _ = optimize_weights(Ms, M0, ncond, M -> crit_pi(M, [2]))     # Ea is the target, as in the paper
    w_D, _ = optimize_weights(Ms, M0, ncond, crit_D)
    base_alloc = Dict("ff_s1" => obs,
                      "pi_Ea" => round_design(w_pi, ncond),
                      "dopt" => round_design(w_D, ncond),
                      "lhs" => lhs_allocation(F, ncond, 1, Xoshiro(11)))
    designs = quick ? ["ff_s1"] : ["ff_s1", "lhs", "pi_Ea", "dopt"]
    cells_list = quick ? [3] : [1, 2, 3, 6]
    noises = quick ? [:normal] : [:normal, :hetero, :t3]
    taus = quick ? [tau_gen] : [0.0, tau_gen]
    make_design(key, cells) = design_from_allocation(F, base_alloc[key] .* cells, sched; kind=:calendar, levels=D.levels)
else
    D = load_cycle(ThesisOED.PARQUET; stage=1, sampling="cLH")
    names = cyc_pub_names()
    model = fade_cyc_pub
    fl0 = fit_nls(D, [log(0.03), 1300.0, 1.0, 0.2, 0.1, 1.0, 0.6]; model=model)
    mm0 = fit_mixed(D, fl0.theta; model=model)
    theta_star, sigma_gen, tau_gen = mm0.theta, mm0.sigma, mm0.tau
    @printf("truth (cycle): sigma=%.5f tau=%.4f\n", sigma_gen, tau_gen)
    sched = rpt_schedule(D; time=:efc)
    F = cycle_factors(D)                                       # observed S1 conditions only
    base_alloc = Dict("clh_s1" => ones(Int, size(F, 1)))
    designs = ["clh_s1"]
    cells_list = quick ? [3] : [1, 3, 6]
    noises = quick ? [:normal] : [:normal, :t3]
    taus = quick ? [tau_gen] : [0.0, tau_gen]
    make_design(key, cells) = design_from_allocation(F, base_alloc[key] .* cells, sched; kind=:cycle)
end

scenarios = [(design=d, cells=c, noise=nz, tau=tau) for d in designs for c in cells_list for nz in noises for tau in taus]
@printf("%d scenarios x %d replicates\n", length(scenarios), reps)

# ---------------------------------------------------------------- one replicate

function one_rep(Dsc, sc, i)
    rng = Xoshiro(50_000 + i)
    d = simulate(Dsc, theta_star, sigma_gen, sc.tau, rng; model=model, noise=sc.noise)
    fl = fit_nls(d, theta_star; model=model)
    multi = sc.cells >= 2
    boot = multi ? cluster_bootstrap(d, fl.theta, B, rng; model=model) : nothing
    wild, wild_t = wild_cluster_boot_t(d, fl, B, rng; model=model)
    mm = (multi && sc.tau > 0) ? fit_mixed(d, fl.theta; model=model) : nothing
    tab = interval_table(d, fl, names; model=model, mm=mm, boot=boot, wild=wild, wild_t=wild_t, profile=true)
    return [merge((design=sc.design, cells=sc.cells, noise=string(sc.noise), tau=sc.tau, rep=i, truth=theta_star[j]), tab[j])
            for j in eachindex(names)]
end

rows = NamedTuple[]
t_start = time()
for (k, sc) in enumerate(scenarios)
    Dsc = make_design(sc.design, sc.cells)
    failed = Threads.Atomic{Int}(0)
    Threads.@threads for i in 1:reps
        try
            r = one_rep(Dsc, sc, i)
            lock(LOCK) do
                append!(rows, r)
            end
        catch e
            Threads.atomic_add!(failed, 1)
        end
    end
    @printf("  scenario %d/%d %s cells=%d noise=%s tau=%.3f: %d failed (%.0f s)\n", k, length(scenarios), sc.design,
            sc.cells, sc.noise, sc.tau, failed[], time() - t_start)
end

out = joinpath(OUT, "coverage_grid_" * arm * ".parquet")
Parquet2.writefile(out, DataFrame(rows))
@printf("saved %d rows to %s (%.0f s)\n", length(rows), out, time() - t_start)
