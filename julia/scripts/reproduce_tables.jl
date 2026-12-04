# Reproduction of Stroebl et al. (2026) Tables D.2 and D.3: published model forms, three data cases each,
# MLE (= NLS) point estimates, blockwise (cell-level) bootstrap SDs, and FIM relative SDs (their Figs. 4 and 6).
#
# Known differences from the paper, to be documented next to any discrepancy:
#   * amplitude is free (see StroeblModels), so only the exponents theta0, theta1 (= 1/p1), theta2, ... are
#     compared; theta1 and its SD come from the delta method on p1;
#   * capacity is relative to the first regular check-up, not to the entry test, and only CU/exCU rows are used;
#   * the paper removed 48 of 1876 (calendar) and ~48 of ~1876 (cycle) outlier points by the dataset descriptor's
#     criteria; no outlier removal is applied here;
#   * the calendar fit uses SoC <= 0.8 as in the paper; the bootstrap resamples cells within condition.
#
# Usage (repo root): julia -t auto --project=julia julia/scripts/reproduce_tables.jl [B=2000]
# Outputs in results/repro/: table_D2_reproduced.csv, table_D3_reproduced.csv, table_D2_D3_comparison.md

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED, .ThesisOED.CalendarModel, .ThesisOED.StroeblModels, .ThesisOED.Inference
using LinearAlgebra, Statistics, Random, Printf, DataFrames, CSV

B = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2000
OUT = ThesisOED.results_dir("repro")
PQ = ThesisOED.PARQUET

const CASES = [(1, "S1", [(1, "FF")]), (2, "S1+S2a", [(1, "FF"), (2, "FF")]), (3, "S1+S2b", [(1, "FF"), (2, "pi")])]
const CASES_CYC = [(1, "S1", [(1, "cLH")]), (2, "S1+S2a", [(1, "cLH"), (2, "cLH")]), (3, "S1+S2b", [(1, "cLH"), (2, "pi")])]

"""Fit, bootstrap and FIM-relative-SD for one case; returns a row with every parameter's estimate and SDs."""
function one_case(D, model, theta0, names; B)
    fl = fit_nls(D, theta0; model=model)
    se_f = sqrt.(diag(fl.cov))
    draws = cluster_bootstrap(D, fl.theta, B, Xoshiro(2026); model=model)
    se_b = vec(std(draws; dims=1))
    row = Dict{String,Any}("n_rows" => fl.n, "n_cells" => length(D.cell_ids), "n_conditions" => length(D.conds),
                           "sigma" => sqrt(fl.rss / (fl.n - fl.p)), "B_ok" => size(draws, 1))
    for (j, nm) in enumerate(names)
        row["est_" * nm] = fl.theta[j]
        row["sd_boot_" * nm] = se_b[j]
        row["sd_fisher_" * nm] = se_f[j]
        row["relsd_fisher_" * nm] = se_f[j] / abs(fl.theta[j])
    end
    # theta1 = 1 / p1 with the delta method
    j = findfirst(==("p1_invtheta1"), names)
    row["est_theta1"] = 1 / fl.theta[j]
    row["sd_boot_theta1"] = std(1 ./ draws[:, j])
    row["sd_fisher_theta1"] = se_f[j] / fl.theta[j]^2
    return row
end

# ---------------------------------------------------------------- calendar (Table D.2)

cal = DataFrame()
for (k, label, arms) in CASES
    D = load_calendar(PQ; arms=arms, soc_max=0.8)
    r = one_case(D, fade_cal_pub, [log(0.05), 4000.0, 1.2, 0.6], cal_pub_names(); B=B)
    r["case"] = k; r["data"] = label
    push!(cal, r; cols=:union)
    @printf("calendar case %d (%s): theta0=%.0f (boot SD %.1f, FIM rel SD %.2f%%)  theta1=%.3f  theta2=%.3f\n", k, label,
            r["est_theta0_K"], r["sd_boot_theta0_K"], 100 * r["relsd_fisher_theta0_K"], r["est_theta1"], r["est_theta2"])
end
CSV.write(joinpath(OUT, "table_D2_reproduced.csv"), cal)

# ---------------------------------------------------------------- cycle (Table D.3)

cyc = DataFrame()
for (k, label, arms) in CASES_CYC
    D = load_cycle(PQ; arms=arms)
    r = one_case(D, fade_cyc_pub, [log(0.03), 1300.0, 1.0, 0.2, 0.1, 1.0, 0.6], cyc_pub_names(); B=B)
    r["case"] = k; r["data"] = label
    push!(cyc, r; cols=:union)
    @printf("cycle case %d (%s): theta0=%.0f theta2=%.2f (boot SD %.2f) theta3=%.2f (boot SD %.2f) theta5=%.3f\n", k, label,
            r["est_theta0_K"], r["est_theta2_Cch"], r["sd_boot_theta2_Cch"], r["est_theta3_Cdch"], r["sd_boot_theta3_Cdch"],
            r["est_theta5_EFC"])
end
CSV.write(joinpath(OUT, "table_D3_reproduced.csv"), cyc)

# ---------------------------------------------------------------- side-by-side comparison

pub2, pub3 = published_D2(), published_D3()
open(joinpath(OUT, "table_D2_D3_comparison.md"), "w") do io
    println(io, "# Stroebl et al. (2026) Tables D.2 / D.3 vs reproduction (B = $B cell-level bootstrap draws)\n")
    println(io, "## Calendar (Table D.2)\n")
    println(io, "| Case | theta0 pub | theta0 repro | SD pub | SD repro | theta1 pub | theta1 repro | theta2 pub | theta2 repro | SD2 pub | SD2 repro |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for k in 1:3
        r = cal[cal.case .== k, :][1, :]
        @printf(io, "| %d (%s) | %.0f | %.0f | %.1f | %.1f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |\n", k, r.data,
                pub2.theta0[k], r.est_theta0_K, pub2.sd0[k], r.sd_boot_theta0_K, pub2.theta1[k], r.est_theta1,
                pub2.theta2[k], r.est_theta2, pub2.sd2[k], r.sd_boot_theta2)
    end
    println(io, "\nPublished gain: Case 3 SD(theta0) / Case 2 = $(round(pub2.sd0[3] / pub2.sd0[2]; digits=3)) (28% reduction).")
    r2, r3 = cal[cal.case .== 2, :][1, :], cal[cal.case .== 3, :][1, :]
    @printf(io, "Reproduced: %.3f.\n\n", r3.sd_boot_theta0_K / r2.sd_boot_theta0_K)
    println(io, "## Cycle (Table D.3)\n")
    println(io, "| Case | theta0 pub/repro | theta1 pub/repro | theta2 pub/repro | SD2 pub/repro | theta3 pub/repro | SD3 pub/repro | theta4 pub/repro | theta5 pub/repro |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for k in 1:3
        r = cyc[cyc.case .== k, :][1, :]
        @printf(io, "| %d (%s) | %.0f / %.0f | %.3f / %.3f | %.2f / %.2f | %.2f / %.2f | %.2f / %.2f | %.1f / %.1f | %.2f / %.2f | %.3f / %.3f |\n",
                k, r.data, pub3.theta0[k], r.est_theta0_K, pub3.theta1[k], r.est_theta1, pub3.theta2[k], r.est_theta2_Cch,
                pub3.sd2[k], r.sd_boot_theta2_Cch, pub3.theta3[k], r.est_theta3_Cdch, pub3.sd3[k], r.sd_boot_theta3_Cdch,
                pub3.theta4[k], r.est_theta4_DoD, pub3.theta5[k], r.est_theta5_EFC)
    end
    println(io, "\nFIM relative SDs on S1 (paper: calendar theta0 4.46%; cycle theta2 23.8%, theta3 9.5%):")
    rc, rz = cal[cal.case .== 1, :][1, :], cyc[cyc.case .== 1, :][1, :]
    @printf(io, "calendar theta0 %.2f%%; cycle theta2 %.1f%%, theta3 %.1f%%.\n", 100 * rc.relsd_fisher_theta0_K,
            100 * rz.relsd_fisher_theta2_Cch, 100 * rz.relsd_fisher_theta3_Cdch)
end
println("wrote reproduction tables to ", OUT)
