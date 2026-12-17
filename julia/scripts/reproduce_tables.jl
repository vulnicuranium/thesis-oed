# Reproduction of Stroebl et al. (2026) Tables D.2 and D.3: published model forms, three data cases each,
# NLS point estimates, and the standard deviation of every parameter under several uncertainty methods.
#
# Conventions (reference=:entry, see `load_calendar`): capacity relative to the entry test at 23 degC, time and
# throughput counted from it, every regular check-up kept. This is the paper's convention and the one under
# which the calendar estimates come out close to Table D.2; the earlier first-check-up reference did not.
#
# The paper reports a "blockwise bootstrap" without saying what a block is, so the SD of each parameter is
# computed six ways and the calendar OED gain (SD of theta0, Case 3 / Case 2; published 0.717) is reported
# under each:
#   fisher            Gauss-Newton covariance, rows independent
#   sandwich          cluster-robust covariance, cells as clusters
#   boot_within       cells resampled within condition (the scheme used so far in this repository)
#   boot_pooled       cells resampled from the pooled set of cells
#   boot_residual     residuals resampled iid over rows
#   wild              wild cluster bootstrap, Rademacher sign per cell
#
# Remaining differences from the paper: amplitude is a free parameter (the paper fixes it through EOL_C and
# t_ref, whose values it does not give); no outlier removal (the paper removes points by the dataset
# descriptor's incident list); the cycle fit uses total loss (no calendar component subtracted).
# The SoC exponent is estimated as p1 = 1/theta1, as printed in Eqs. (18) and (21). For the cycle C-rate and DoD
# exponents the table shows both the fitted exponent e and 1/e, because the published values are not
# plausible as direct exponents.
#
# Usage (repo root): julia -t auto --project=julia julia/scripts/reproduce_tables.jl [B=1000]
# Outputs in results/repro/: table_D2_reproduced.csv, table_D3_reproduced.csv, sd_by_method_calendar.csv,
#                            sd_by_method_cycle.csv, table_D2_D3_comparison.md

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Inference
using LinearAlgebra, Statistics, Random, Printf, DataFrames, CSV

B = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1000
OUT = ThesisOED.results_dir("repro")
PQ = ThesisOED.PARQUET

const CASES = [(1, "S1", [(1, "FF")]), (2, "S1+S2a", [(1, "FF"), (2, "FF")]), (3, "S1+S2b", [(1, "FF"), (2, "pi")])]
const CASES_CYC = [(1, "S1", [(1, "cLH")]), (2, "S1+S2a", [(1, "cLH"), (2, "cLH")]), (3, "S1+S2b", [(1, "cLH"), (2, "pi")])]
const METHODS = ["fisher", "sandwich", "boot_within", "boot_pooled", "boot_residual", "wild"]

colsd(M) = vec(std(M; dims=1))

"""Fit one case and return (summary row, long table of SD by method and parameter)."""
function one_case(D, model, theta0, names; B, seed=2026)
    fl = fit_nls(D, theta0; model=model)
    rng = Xoshiro(seed)
    sds = Dict(
        "fisher" => sqrt.(diag(fl.cov)),
        "sandwich" => sqrt.(abs.(diag(sandwich_cov(fl.J, fl.resid, D.cell)))),
        "boot_within" => colsd(cluster_bootstrap(D, fl.theta, B, rng; model=model)),
        "boot_pooled" => colsd(pooled_cell_bootstrap(D, fl.theta, B, rng; model=model)),
        "boot_residual" => colsd(residual_bootstrap(D, fl.theta, fl.resid, B, rng; model=model)),
        "wild" => colsd(wild_cluster_boot(D, fl.theta, fl.resid, B, rng; model=model)))
    row = Dict{String,Any}("n_rows" => fl.n, "n_cells" => length(D.cell_ids), "n_conditions" => length(D.conds),
                           "sigma" => sqrt(fl.rss / (fl.n - fl.p)), "rmse" => sqrt(fl.rss / fl.n))
    long = DataFrame(param=String[], method=String[], estimate=Float64[], sd=Float64[], rel_sd=Float64[])
    for (j, nm) in enumerate(names)
        row["est_" * nm] = fl.theta[j]
        for m in METHODS
            push!(long, (nm, m, fl.theta[j], sds[m][j], sds[m][j] / abs(fl.theta[j])))
        end
    end
    return row, long
end

function run_cases(cases, loader, model, theta0, names)
    summary = DataFrame(); long = DataFrame()
    for (k, label, arms) in cases
        D = loader(arms)
        row, lg = one_case(D, model, theta0, names; B=B)
        row["case"] = k; row["data"] = label
        push!(summary, row; cols=:union)
        lg.case = fill(k, nrow(lg)); lg.data = fill(label, nrow(lg))
        append!(long, lg)
        @printf("  case %d (%s): %d rows, %d cells, %d conditions, sigma=%.5f\n", k, label, row["n_rows"], row["n_cells"],
                row["n_conditions"], row["sigma"])
    end
    return summary, long
end

sd_of(long, case, param, method) = long[(long.case .== case) .& (long.param .== param) .& (long.method .== method), :sd][1]

# ---------------------------------------------------------------- calendar (Table D.2)

println("calendar:")
cal, cal_long = run_cases(CASES, arms -> load_calendar(PQ; arms=arms, soc_max=0.8, reference=:entry), fade_cal_pub,
                          [log(0.02), 4000.0, 1.2, 0.6], cal_pub_names())
CSV.write(joinpath(OUT, "table_D2_reproduced.csv"), cal)
CSV.write(joinpath(OUT, "sd_by_method_calendar.csv"), cal_long)

# ---------------------------------------------------------------- cycle (Table D.3)

println("cycle:")
cyc, cyc_long = run_cases(CASES_CYC, arms -> load_cycle(PQ; arms=arms, reference=:entry), fade_cyc_pub,
                          [log(0.03), 2500.0, 1.0, 0.0, -0.05, 0.1, 0.6], cyc_pub_names())
CSV.write(joinpath(OUT, "table_D3_reproduced.csv"), cyc)
CSV.write(joinpath(OUT, "sd_by_method_cycle.csv"), cyc_long)

# ---------------------------------------------------------------- comparison

pub2, pub3 = published_D2(), published_D3()
open(joinpath(OUT, "table_D2_D3_comparison.md"), "w") do io
    println(io, "# Stroebl et al. (2026) Tables D.2 / D.3 vs reproduction\n")
    println(io, "Entry-test reference, free amplitude, no outlier removal, B = $B draws per bootstrap.\n")
    println(io, "## Calendar point estimates (Table D.2)\n")
    println(io, "| Case | theta0 pub | theta0 repro | theta1 pub | theta1 repro | theta2 pub | theta2 repro |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- |")
    for k in 1:3
        r = cal[cal.case .== k, :][1, :]
        @printf(io, "| %d (%s) | %.0f | %.0f | %.3f | %.3f | %.3f | %.3f |\n", k, r.data, pub2.theta0[k], r.est_theta0_K,
                pub2.theta1[k], 1 / r.est_p1_invtheta1, pub2.theta2[k], r.est_theta2)
    end
    println(io, "\n## SD of theta0 by uncertainty method, and the OED gain\n")
    println(io, "Published blockwise-bootstrap SDs: 103.6, 89.01, 63.78; gain (Case 3 / Case 2) = 0.717.\n")
    println(io, "| Method | Case 1 | Case 2 | Case 3 | Case 3 / Case 2 |")
    println(io, "| --- | --- | --- | --- | --- |")
    for m in METHODS
        s = [sd_of(cal_long, k, "theta0_K", m) for k in 1:3]
        @printf(io, "| %s | %.1f | %.1f | %.1f | %.3f |\n", m, s[1], s[2], s[3], s[3] / s[2])
    end
    println(io, "\nFisher relative SD of theta0 on S1 (paper: 4.46%): ",
            @sprintf("%.2f%%", 100 * sd_of(cal_long, 1, "theta0_K", "fisher") / abs(cal[cal.case .== 1, :est_theta0_K][1])))
    println(io, "\n## Cycle point estimates (Table D.3)\n")
    println(io, "Fitted exponents e are shown with 1/e in brackets; published values are as printed.\n")
    println(io, "| Case | theta0 pub / repro | theta1 pub / repro (1/p1) | theta2 pub / e (1/e) | theta3 pub / e (1/e) | theta4 pub / e (1/e) | theta5 pub / repro | RMSE |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- | --- |")
    for k in 1:3
        r = cyc[cyc.case .== k, :][1, :]
        @printf(io, "| %d (%s) | %.0f / %.0f | %.3f / %.3f | %.2f / %.4f (%.1f) | %.2f / %.4f (%.1f) | %.2f / %.3f (%.1f) | %.3f / %.3f | %.4f |\n",
                k, r.data, pub3.theta0[k], r.est_theta0_K, pub3.theta1[k], 1 / r.est_p1_invtheta1,
                pub3.theta2[k], r.est_theta2_Cch, 1 / r.est_theta2_Cch, pub3.theta3[k], r.est_theta3_Cdch, 1 / r.est_theta3_Cdch,
                pub3.theta4[k], r.est_theta4_DoD, 1 / r.est_theta4_DoD, pub3.theta5[k], r.est_theta5_EFC, r.rmse)
    end
    println(io, "\n## Cycle: SD of the C-rate exponents by method\n")
    println(io, "| Method | Cch: Case 1 | Case 2 | Case 3 | Cdch: Case 1 | Case 2 | Case 3 |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- |")
    for m in METHODS
        a = [sd_of(cyc_long, k, "theta2_Cch", m) for k in 1:3]
        b = [sd_of(cyc_long, k, "theta3_Cdch", m) for k in 1:3]
        @printf(io, "| %s | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f |\n", m, a[1], a[2], a[3], b[1], b[2], b[3])
    end
end
println(read(joinpath(OUT, "table_D2_D3_comparison.md"), String))
