"""Generate every table and every in-text number of the thesis draft from the result files.

Reads results/{repro,c1,c2,c3}/*.csv and draft/generated/cycle_recip_boot.json; writes
draft/generated/numbers.tex (one \\newcommand per number) and draft/generated/tab_*.tex (tabular bodies).
Nothing in the LaTeX sources should be typed from a result file by hand.

Usage (repo root):  python draft/scripts/make_numbers.py
"""
import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = ROOT / "draft" / "generated"
OUT.mkdir(parents=True, exist_ok=True)

# Published values, Stroebl et al. (2026), Tables D.2 and D.3 (estimates and blockwise-bootstrap SDs, Cases 1-3).
PUB_CAL = {"theta0": [4894.0, 3701.0, 3941.0], "sd0": [103.6, 89.01, 63.78],
           "theta1": [0.840, 0.800, 0.820], "sd1": [0.025, 0.025, 0.024],
           "theta2": [0.580, 0.610, 0.580], "sd2": [0.015, 0.017, 0.012]}
PUB_CYC = {"theta0": [1318.0, 1537.0, 1115.0], "sd0": [59.42, 62.54, 72.27],
           "theta1": [0.940, 1.230, 0.870], "sd1": [0.037, 0.050, 0.043],
           "theta2": [19.05, 9.550, 14.10], "sd2": [57.60, 2.099, 38.03],
           "theta3": [-12.81, -21.63, -284.6], "sd3": [2.721, 32.51, 399.6],
           "theta4": [2.07, 2.500, 1.500], "sd4": [0.090, 0.117, 0.084],
           "theta5": [0.600, 0.520, 0.510], "sd5": [0.013, 0.014, 0.008]}
PUB_REL_SD = {"cal_theta0": 4.46, "cyc_theta2": 23.8, "cyc_theta3": 9.5}   # Fisher relative SDs on S1, percent

METHODS = ["fisher", "boot_residual", "sandwich", "wild", "boot_pooled", "boot_within"]
METHOD_NAME = {"fisher": "Fisher", "boot_residual": "Residual bootstrap", "sandwich": "Cluster-robust sandwich (CR1)",
               "wild": "Wild cluster bootstrap", "boot_pooled": "Cell bootstrap, pooled",
               "boot_within": "Cell bootstrap, within condition"}
CASE_NAME = {1: "1 (S1)", 2: "2 (S1+S2a)", 3: "3 (S1+S2b)"}

macros = {}


def num(name, value):
    """Register a LaTeX macro \\<name> holding the string `value`. Names are letters only."""
    assert name.isalpha(), name
    assert name not in macros, name
    macros[name] = str(value)


def f(x, d=2):
    return f"{x:.{d}f}"


def m(x, d=3):
    """Math-mode number with a proper minus sign."""
    return f"\\ensuremath{{{x:.{d}f}}}"


def sci(x, d=2):
    e = int(np.floor(np.log10(abs(x))))
    return f"\\ensuremath{{{x / 10 ** e:.{d}f}\\times10^{{{e}}}}}"


def write_table(name, colspec, header, rows, midrules=()):
    lines = [f"\\begin{{tabular}}{{{colspec}}}", "\\toprule", " & ".join(header) + " \\\\", "\\midrule"]
    for i, r in enumerate(rows):
        if i in midrules:
            lines.append("\\midrule")
        lines.append(" & ".join(str(c) for c in r) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    (OUT / f"tab_{name}.tex").write_text("\n".join(lines) + "\n")


# ------------------------------------------------------------------ reproduction: storage
d2 = pd.read_csv(RES / "repro/table_D2_reproduced.csv").sort_values("case").reset_index(drop=True)
th0 = d2.est_theta0_K.values
th1 = (1 / d2.est_p1_invtheta1).values
th2 = d2.est_theta2.values
write_table("d2", "@{}lrrrrrrrrr@{}",
            ["Case", "Rows", "Cells", "Cond.", r"$\theta_0$ pub.", r"$\theta_0$", r"$\theta_1$ pub.", r"$\theta_1$",
             r"$\theta_2$ pub.", r"$\theta_2$"],
            [[CASE_NAME[c], d2.n_rows[i], d2.n_cells[i], d2.n_conditions[i], f(PUB_CAL["theta0"][i], 0), f(th0[i], 0),
              f(PUB_CAL["theta1"][i], 3), f(th1[i], 3), f(PUB_CAL["theta2"][i], 3), f(th2[i], 3)]
             for i, c in enumerate(d2.case)])
low = 100 * (1 - th0 / np.array(PUB_CAL["theta0"]))
num("CalThZeroLowMin", f(low.min(), 0)); num("CalThZeroLowMax", f(low.max(), 0))
num("CalThOneMaxDiff", f(np.abs(th1 - PUB_CAL["theta1"]).max(), 3))
num("CalThTwoMaxDiff", f(np.abs(th2 - PUB_CAL["theta2"]).max(), 3))
num("CalCellsA", d2.n_cells[0]); num("CalCellsB", d2.n_cells[1]); num("CalCellsC", d2.n_cells[2])
num("CalRmseA", f(d2.rmse[0], 4))

sdc = pd.read_csv(RES / "repro/sd_by_method_calendar.csv")
t0 = sdc[sdc.param == "theta0_K"].pivot(index="method", columns="case", values="sd")
num("CalFisherRelSD", f(100 * sdc[(sdc.param == "theta0_K") & (sdc.method == "fisher") & (sdc.case == 1)].rel_sd.iloc[0], 2))
num("CalFisherRelSDPub", f(PUB_REL_SD["cal_theta0"], 2))
gain = t0[3] / t0[2]
rows = [["Published ``blockwise bootstrap''"] + [f(v, 1) for v in PUB_CAL["sd0"]] + [f(PUB_CAL["sd0"][2] / PUB_CAL["sd0"][1], 2)]]
rows += [[METHOD_NAME[k]] + [f(t0.loc[k, c], 1) for c in (1, 2, 3)] + [f(gain[k], 2)] for k in METHODS]
write_table("sd_theta0", "@{}lrrrr@{}", ["SD of $\\theta_0$", "Case 1", "Case 2", "Case 3", "Case 3 / Case 2"], rows, midrules=(1,))
num("GainPub", f(PUB_CAL["sd0"][2] / PUB_CAL["sd0"][1], 2))
for k, nm in zip(METHODS, ["Fisher", "Resid", "Sandwich", "Wild", "Pooled", "Within"]):
    num("Gain" + nm, f(gain[k], 2))
num("GainMin", f(gain.min(), 2)); num("GainMax", f(gain.max(), 2))
num("SandwichOverPubGrid", f(t0.loc["sandwich", 2] / PUB_CAL["sd0"][1], 1))
num("SandwichOverPubPi", f(t0.loc["sandwich", 3] / PUB_CAL["sd0"][2], 1))

# published SDs against three of the methods (appendix); theta1 = 1/p1 by the delta method
p1 = d2.est_p1_invtheta1.values
tp = sdc[sdc.param == "p1_invtheta1"].pivot(index="method", columns="case", values="sd")
t2 = sdc[sdc.param == "theta2"].pivot(index="method", columns="case", values="sd")
rows = []
for lab, pub, tab, scale, d in (("$\\theta_0$", PUB_CAL["sd0"], t0, [1, 1, 1], 1), ("$\\theta_1$", PUB_CAL["sd1"], tp, 1 / p1 ** 2, 3),
                                ("$\\theta_2$", PUB_CAL["sd2"], t2, [1, 1, 1], 3)):
    for i, c in enumerate((1, 2, 3)):
        rows.append([lab if i == 0 else "", c, f(pub[i], d)] + [f(tab.loc[k, c] * scale[i], d) for k in ("fisher", "boot_within", "sandwich")])
write_table("pub_sd", "@{}llrrrr@{}", ["SD of", "Case", "Published", "Fisher", "Cells within cond.", "Sandwich"], rows, midrules=(3, 6))

# ------------------------------------------------------------------ reproduction: cycling
d3 = pd.read_csv(RES / "repro/table_D3_reproduced.csv").sort_values("case").reset_index(drop=True)
e2, e3, e4 = d3.est_theta2_Cch.values, d3.est_theta3_Cdch.values, d3.est_theta4_DoD.values
rows = []
for i, c in enumerate(d3.case):
    rows.append([CASE_NAME[c], d3.n_cells[i],
                 f"{PUB_CYC['theta0'][i]:.0f} / {d3.est_theta0_K[i]:.0f}",
                 f"{1 / PUB_CYC['theta1'][i]:.3f} / {d3.est_p1_invtheta1[i]:.3f}",
                 f"{m(1 / PUB_CYC['theta2'][i])} / {m(e2[i])}",
                 f"{m(1 / PUB_CYC['theta3'][i], 4 if abs(1 / PUB_CYC['theta3'][i]) < 0.01 else 3)} / {m(e3[i])}",
                 f"{PUB_CYC['theta4'][i]:.2f} / {e4[i]:.3f}",
                 f"{PUB_CYC['theta5'][i]:.2f} / {d3.est_theta5_EFC[i]:.3f}"])
write_table("d3", "@{}lrrrrrrr@{}",
            ["Case", "Cells", r"$\theta_0$", r"$1/\theta_1$ vs $p_1$", r"$1/\theta_2$ vs $e_2$", r"$1/\theta_3$ vs $e_3$",
             r"$\theta_4$ vs $e_4$", r"$\theta_5$"], rows)
num("CycRows", ", ".join(str(v) for v in d3.n_rows)); num("CycRmseAll", ", ".join(f(v, 4) for v in d3.rmse))
ratio0 = d3.est_theta0_K.values / np.array(PUB_CYC["theta0"])
num("CycThZeroRatioMin", f(ratio0.min(), 1)); num("CycThZeroRatioMax", f(ratio0.max(), 1))
num("CycExpMaxAbs", f(max(np.abs(np.r_[e2, e3]).max(), 0), 2))
num("CycETwoA", m(e2[0])); num("CycETwoB", m(e2[1])); num("CycETwoC", m(e2[2]))
num("CycEThreeA", m(e3[0])); num("CycEThreeB", m(e3[1])); num("CycEThreeC", m(e3[2]))
num("CycRmseA", f(d3.rmse[0], 4))

sdz = pd.read_csv(RES / "repro/sd_by_method_cycle.csv")
z2 = sdz[sdz.param == "theta2_Cch"].pivot(index="method", columns="case", values="sd")
z3 = sdz[sdz.param == "theta3_Cdch"].pivot(index="method", columns="case", values="sd")
rows = [[METHOD_NAME[k], f(z2.loc[k, 2], 4), f(z2.loc[k, 3], 4), f(z2.loc[k, 3] / z2.loc[k, 2], 2),
         f(z3.loc[k, 2], 4), f(z3.loc[k, 3], 4), f(z3.loc[k, 3] / z3.loc[k, 2], 2)] for k in METHODS]
rows.append(["Published SD of $\\theta_2$, $\\theta_3$", f(PUB_CYC["sd2"][1], 2), f(PUB_CYC["sd2"][2], 1),
             f(PUB_CYC["sd2"][2] / PUB_CYC["sd2"][1], 1), f(PUB_CYC["sd3"][1], 1), f(PUB_CYC["sd3"][2], 1),
             f(PUB_CYC["sd3"][2] / PUB_CYC["sd3"][1], 1)])
write_table("cyc_sd", "@{}lrrrrrr@{}",
            ["", "$e_2$: Case 2", "Case 3", "ratio", "$e_3$: Case 2", "Case 3", "ratio"], rows, midrules=(len(METHODS),))
ratios = np.r_[(z2[3] / z2[2]).values, (z3[3] / z3[2]).values]
num("CycRatioMin", f(ratios.min(), 2)); num("CycRatioMax", f(ratios.max(), 2))
num("CycRedMin", f(100 * (1 - ratios.max()), 0)); num("CycRedMax", f(100 * (1 - ratios.min()), 0))
num("CycFisherRelSDCh", f(100 * sdz[(sdz.param == "theta2_Cch") & (sdz.method == "fisher") & (sdz.case == 1)].rel_sd.abs().iloc[0], 0))
num("CycFisherRelSDDch", f(100 * sdz[(sdz.param == "theta3_Cdch") & (sdz.method == "fisher") & (sdz.case == 1)].rel_sd.abs().iloc[0], 0))
num("CycPubBlowTwo", f(PUB_CYC["sd2"][2] / PUB_CYC["sd2"][1], 0)); num("CycPubBlowThree", f(PUB_CYC["sd3"][2] / PUB_CYC["sd3"][1], 0))

# every cycling parameter, Cases 1 / 2 / 3 (appendix)
plab = {"theta0_K": ("$\\theta_0$ (K)", 0), "p1_invtheta1": ("$p_1$ (SoC)", 3), "theta2_Cch": ("$e_2$ ($C_{\\mathrm{ch}}$)", 4),
        "theta3_Cdch": ("$e_3$ ($C_{\\mathrm{dch}}$)", 4), "theta4_DoD": ("$e_4$ (DoD)", 4), "theta5_EFC": ("$\\theta_5$ (throughput)", 4)}
for part, meths in (("a", METHODS[:3]), ("b", METHODS[3:])):
    rows = []
    for par, (lab, d) in plab.items():
        tt = sdz[sdz.param == par].pivot(index="method", columns="case", values="sd")
        rows.append([lab] + [" / ".join(f(tt.loc[k, c], d) for c in (1, 2, 3)) for k in meths])
    write_table("cyc_sd_all_" + part, "@{}llll@{}", ["SD, Cases 1 / 2 / 3"] + [METHOD_NAME[k] for k in meths], rows)

# reciprocal: within-condition cell bootstrap draws of the fitted exponents (Python cross-check)
boot = json.loads((OUT / "cycle_recip_boot.json").read_text())
rb = {}
for case in ("2", "3"):
    for key in ("cch", "cdch"):
        e = np.array(boot[case][key])
        rb[case, key] = (e.std(ddof=1), (1 / e).std(ddof=1), (np.abs(e) < 0.01).mean())
num("RecipDraws", len(boot["2"]["cch"]))
num("RecipSDChTwo", f(rb["2", "cch"][1], 0)); num("RecipSDChThree", f(rb["3", "cch"][1], 1))
num("RecipSDDchTwo", f(rb["2", "cdch"][1], 0)); num("RecipSDDchThree", f(rb["3", "cdch"][1], 0))
num("RecipNearZeroShare", f(100 * rb["3", "cdch"][2], 0))

# ------------------------------------------------------------------ C2: coverage
cov = pd.read_csv(RES / "c2/coverage_s1_wellspec_vs_misspec.csv")
pname = {"log_k_ref": r"$\log k_{\mathrm{ref}}$", "Ea_kJ": "$E_a$", "delta_soc0.05": r"$\delta_{0.05}$", "delta_soc0.2": r"$\delta_{0.20}$",
         "delta_soc0.8": r"$\delta_{0.80}$", "delta_soc1.0": r"$\delta_{1.00}$", "z": "$z$"}
w, ms = cov[cov.scenario == "wellspec"].set_index("param"), cov[cov.scenario == "misspec"].set_index("param")
write_table("cov", "@{}lrrrrrrrr@{}",
            ["Parameter", "Fisher", "Boot.\\ Wald", "Boot.\\ pct", "Mixed", "Fisher", "Boot.\\ Wald", "Boot.\\ pct", "Mixed"],
            [[pname[p]] + [f(w.loc[p, c]) for c in ("cov_fisher", "cov_bootwald", "cov_bootpct", "cov_mixed")]
             + [f(ms.loc[p, c]) for c in ("cov_fisher", "cov_bootwald", "cov_bootpct", "cov_mixed")] for p in pname])
write_table("cov_se", "@{}lrrrr@{}", ["Parameter", "SD of estimate", "Fisher SE", "Bootstrap SE", "Mixed SE"],
            [[pname[p], f(w.loc[p, "sd_nls"], 3), f(w.loc[p, "se_fisher"], 3), f(w.loc[p, "se_boot"], 3), f(w.loc[p, "se_mixed"], 3)] for p in pname])
rate = [p for p in pname if p != "z"]
fr = w.loc[rate, "cov_fisher"].sort_values()
num("CovReps", int(w.n_reps.iloc[0]))
num("CovFisherRateMin", f(fr.iloc[0])); num("CovFisherFiveMax", f(fr.iloc[4])); num("CovFisherSixth", f(fr.iloc[5]))
num("CovFisherZ", f(w.loc["z", "cov_fisher"])); num("CovFisherMean", f(w.cov_fisher.mean()))
num("CovBootMin", f(w.cov_bootpct.min())); num("CovBootMax", f(w.cov_bootpct.max()))
num("CovMixedMin", f(w.cov_mixed.min())); num("CovMixedMax", f(w.cov_mixed.max()))
num("CovMixedMisMin", f(ms.cov_mixed.min())); num("CovMixedMisMax", f(ms.cov_mixed.max()))
num("CovFisherMisMin", f(ms.cov_fisher.min())); num("CovFisherMisMax", f(ms.cov_fisher.max()))
num("CovBootMisMin", f(ms.cov_bootpct.min())); num("CovBootMisMax", f(ms.cov_bootpct.max()))
bs = pd.read_csv(RES / "c2/bsfim_ratio_summary.csv")
bw = bs[bs.scenario == "wellspec"]
num("BsFimMedMin", f(bw.q50.min())); num("BsFimMedMax", f(bw.q50.max()))
num("BsFimLow", f(bw.q05.min())); num("BsFimHigh", f(bw.q95.max()))
bm = bs[bs.scenario == "misspec"]
num("BsFimMisMedMin", f(bm.q50.min())); num("BsFimMisMedMax", f(bm.q50.max()))

# ------------------------------------------------------------------ C1: checks on round-1 data
d1 = pd.read_csv(RES / "c1/d1_parameters.csv").set_index(["model", "param"])
d4 = pd.read_csv(RES / "c1/d4_cluster_ratio.csv")
fit = pd.read_csv(RES / "c1/d2_fit_stats.csv").set_index("model")
sup = pd.read_csv(RES / "c1/d2_support.csv")
noi = pd.read_csv(RES / "c1/d3_noise.csv").set_index("model")
spec = pd.read_csv(RES / "c1/d1_spectra.csv")


def d4v(arm, src, key):
    r = d4[(d4.arm == arm) & (d4.tau_source == src) & d4.param.str.startswith(key)]
    return r.D4.iloc[0]


def tau_sigma(arm, src):
    r = d4[(d4.arm == arm) & (d4.tau_source == src)].iloc[0]
    return r.tau, r.sigma


TARGETS = {"cal": ("calendar_published", "theta0_K", "calendar"), "ch": ("cycle_published", "theta2_Cch", "cycle"),
           "dch": ("cycle_published", "theta3_Cdch", "cycle")}
rel = {k: d1.loc[(mod, par), "fim_rel_sd"] for k, (mod, par, _) in TARGETS.items()}
vif = {k: d1.loc[(mod, par), "vif"] for k, (mod, par, _) in TARGETS.items()}
share = {k: d1.loc[(mod, par), "share_sloppiest_direction"] for k, (mod, par, _) in TARGETS.items()}
dsat = {k: d4v(arm, "saturated", par) for k, (_, par, arm) in TARGETS.items()}
down = {k: d4v(arm, "own model", par) for k, (_, par, arm) in TARGETS.items()}
cell = {k: rel[k] / np.sqrt(dsat[k]) for k in TARGETS}
for k, nm in (("cal", "Cal"), ("ch", "CycCh"), ("dch", "CycDch")):
    num("RelSD" + nm, f(100 * rel[k], 1 if k == "cal" else 0))
    num("CellRelSD" + nm, f(100 * cell[k], 1 if k == "cal" else 0))
    num("Vif" + nm, f(vif[k], 1))
    num("Share" + nm, f(100 * share[k], 2 if share[k] > 0.999 else 1))
    num("Dfour" + nm, f(dsat[k], 2 if k == "cal" else 3))
    num("DfourOwn" + nm, f(down[k], 2 if k == "cal" else 3))
num("OverstateCal", f(100 * (1 / dsat["cal"] - 1), 0))
num("OverstateCycMin", f(1 / max(dsat["ch"], dsat["dch"]), 0)); num("OverstateCycMax", f(1 / min(dsat["ch"], dsat["dch"]), 0))
for arm, nm in (("calendar", "Cal"), ("cycle", "Cyc")):
    ts, ss = tau_sigma(arm, "saturated"); to, _ = tau_sigma(arm, "own model")
    num("Tau" + nm, f(ts, 3)); num("Sig" + nm, f(ss, 4)); num("TauOwn" + nm, f(to, 3))
num("TauCycRatio", f(tau_sigma("cycle", "own model")[0] / tau_sigma("cycle", "saturated")[0], 1))


def slop(model, col):
    return -spec[spec.model == model][col].min()


num("SlopCalRel", f(slop("calendar_published", "log10_rel_to_max"))); num("SlopCycRel", f(slop("cycle_published", "log10_rel_to_max")))
num("SlopCalCorr", f(slop("calendar_published", "log10_rel_to_max_corr"))); num("SlopCycCorr", f(slop("cycle_published", "log10_rel_to_max_corr")))
fc, fz = fit.loc["calendar_published"], fit.loc["cycle_published"]
num("RsqCal", f(fc.r2adj, 3)); num("RsqCyc", f(fz.r2adj, 3)); num("RsqCycReduced", f(fit.loc["cycle_reduced", "r2adj"], 3))
num("LofCal", f"F({int(fc.lof_df1)},{int(fc.lof_df2)}) = {fc.lof_F:.1f}"); num("LofCyc", f"F({int(fz.lof_df1)},{int(fz.lof_df2)}) = {fz.lof_F:.1f}")
num("LofPCal", sci(fc.lof_p, 1)); num("RmseCal", f(fc.rmse, 4)); num("RmseCyc", f(fz.rmse, 4))
sc, sz = sup[sup.arm == "calendar"], sup[sup.arm == "cycle"]
num("LevCal", f(sc.leverage_ratio.max())); num("LevCycMax", f(sz.leverage_ratio.max())); num("LevCycMin", f(sz.leverage_ratio.min()))
num("LevCycNMax", int((sz.leverage_ratio > 0.99 * sz.leverage_ratio.max()).sum())); num("LevCycN", len(sz))
num("DistCal", f(sc.min_dist_to_S1.min())); num("DistCycMin", f(sz.min_dist_to_S1.min())); num("DistCycMax", f(sz.min_dist_to_S1.max()))
nc, nz = noi.loc["calendar_published"], noi.loc["cycle_published"]
num("KurtCal", m(nc.excess_kurtosis, 2)); num("KurtCyc", f(nz.excess_kurtosis, 1))
num("HetTCal", f(nc.abs_resid_slope_t, 2)); num("HetTCyc", f(nz.abs_resid_slope_t, 1))
num("ShapCal", f(nc.shapiro_p, 3)); num("ShapCyc", sci(nz.shapiro_p, 1))

write_table("checks", "@{}llrrl@{}", ["Check", "Quantity", "Storage", "Cycling", "Cut-off"], [
    ["$D_1$ identifiability", "Cell-level relative SD of the target", f"{100 * cell['cal']:.1f}\\%", f"{100 * cell['ch']:.0f}\\%, {100 * cell['dch']:.0f}\\%", "$>50\\%$"],
    ["$D_2$ adequacy", "Adjusted $R^2$ of the maintained model", f(fc.r2adj, 3), f(fz.r2adj, 3), "$<0.95$"],
    ["$D_2$ support", "Leverage ratio of the proposed points", f(sc.leverage_ratio.max()), f(sz.leverage_ratio.max()), "$>1.5$"],
    ["$D_3$ noise", "Excess kurtosis of residuals", m(nc.excess_kurtosis, 2), f(nz.excess_kurtosis, 1), "$>3$"],
    ["$D_3$ noise", "$t$ of $|\\text{residual}|$ on fitted loss", f(nc.abs_resid_slope_t, 2), f(nz.abs_resid_slope_t, 1), "$>4$"],
    ["$D_4$ clustering", "Naive / per-cell variance of the target", f(dsat["cal"], 2), f"{dsat['ch']:.3f}, {dsat['dch']:.3f}", "$<0.5$"]])

lab4 = {"logA": r"$\log A$", "theta0_K": r"$\theta_0$", "p1_invtheta1": "$p_1$", "theta2": r"$\theta_2$ (time)", "theta2_Cch": "$e_2$",
        "theta3_Cdch": "$e_3$", "theta4_DoD": "$e_4$", "theta5_EFC": r"$\theta_5$ (throughput)"}
rows = []
for arm, armname in (("calendar", "Storage"), ("cycle", "Cycling")):
    sub = d4[d4.arm == arm]
    pars = sub[sub.tau_source == "saturated"].param.tolist()
    for i, p in enumerate(pars):
        key = p.split(" ")[0]
        tgt = " (target)" if "target" in p else ""
        rows.append([armname if i == 0 else "", lab4[key] + tgt, f(sub[(sub.tau_source == "saturated") & (sub.param == p)].D4.iloc[0], 3),
                     f(sub[(sub.tau_source == "own model") & (sub.param == p)].D4.iloc[0], 3)])
write_table("d4", "@{}llrr@{}", ["Arm", "Parameter", "$D_4$, $\\tau$ from saturated mean", "$D_4$, $\\tau$ from own model"], rows, midrules=(4,))
num("DfourCalTime", f(d4v("calendar", "saturated", "theta2"), 2)); num("DfourCycThroughput", f(d4v("cycle", "saturated", "theta5_EFC"), 2))
num("DfourCalSoc", f(d4v("calendar", "saturated", "p1_invtheta1"), 2))

lab1 = dict(lab4)
rows = []
for model, armname in (("calendar_published", "Storage"), ("cycle_published", "Cycling")):
    sub = d1.loc[model]
    for i, (p, r) in enumerate(sub.iterrows()):
        rows.append([armname if i == 0 else "", lab1[p], m(r.estimate, 3) if abs(r.estimate) < 100 else f(r.estimate, 0), f"{100 * r.fim_rel_sd:.1f}\\%",
                     f(r.share_sloppiest_direction, 4 if r.share_sloppiest_direction > 0.999 else 3), f(r.share_sloppiest_corr, 2), f(r.vif, 1)])
write_table("d1", "@{}llrrrrr@{}", ["Arm", "Parameter", "Estimate", "Fisher rel.\\ SD", "Share, $|\\theta|$ scaling", "Share, corr.\\ coord.", "VIF"],
            rows, midrules=(4,))

# ------------------------------------------------------------------ C3: design program
sw = {arm: pd.read_csv(RES / f"c3/{arm}_sdp_sweep.csv") for arm in ("calendar", "cycle")}
ds = {arm: pd.read_csv(RES / f"c3/{arm}_sdp_designs.csv") for arm in ("calendar", "cycle")}


def row(arm, target, rho=None):
    s = sw[arm]
    s = s[s.target == target]
    return s[np.isclose(s.rho, rho)].iloc[0] if rho is not None else s.iloc[0]


def cond(label):
    p = label.replace("C/", "/").split("/")
    v = [float(x) for x in p]
    if len(v) == 2:
        return f"{v[0]:g}\\,$^\\circ$C / {100 * v[1]:.0f}\\%"
    return f"{v[0]:g}\\,$^\\circ$C / {100 * v[1]:.0f}\\% / {v[2]:g}C / {v[3]:g}C / {100 * v[4]:.0f}\\%"


def support(arm, col, top=None):
    d = ds[arm]
    s = d[d[col] > 1e-3].sort_values(col, ascending=False)
    items = [f"{100 * w:.0f}\\% at {cond(c)}" for c, w in zip(s.candidate, s[col])]
    return items if top is None else items[:top], len(s)


co, cn = row("calendar", "pi", 0.0), row("calendar", "pi_naive_info")
cp, cg = row("calendar", "pi_realized_S2b_piOED"), row("calendar", "pi_realized_S2a_grid")
so, _ = support("calendar", "pi_rho0.00_w"); sn, _ = support("calendar", "pi_naive_info_w")
write_table("design_cal", "@{}p{8.2cm}rrr@{}", ["Design for 12 new cells", "Var($\\theta_0$)", "SD($\\theta_0$)", "$\\div$ optimum"], [
    ["Optimum, per-cell information: " + ", ".join(so), f(co.psi, 0), f(np.sqrt(co.psi), 1), "1.00"],
    ["Optimum rounded to whole cells", f(co.psi_rounded, 0), f(np.sqrt(co.psi_rounded), 1), f(co.psi_rounded / co.psi, 3)],
    ["Optimum under naive information: " + ", ".join(sn), f(cn.psi, 0), f(np.sqrt(cn.psi), 1), f(cn.price_of_insurance, 2)],
    ["Realized S2b pi-OED arm (12 cells at 23\\,$^\\circ$C / 80\\%)", f(cp.psi, 0), f(np.sqrt(cp.psi), 1), f(cp.price_of_insurance, 2)],
    ["Realized S2a grid arm (9 cells)", f(cg.psi, 0), f(np.sqrt(cg.psi), 1), f(cg.price_of_insurance, 2)]])
num("SDCalOpt", f(np.sqrt(co.psi), 1)); num("SDCalNaive", f(np.sqrt(cn.psi), 1)); num("SDCalPi", f(np.sqrt(cp.psi), 1)); num("SDCalGrid", f(np.sqrt(cg.psi), 1))
num("RatioCalNaive", f(cn.price_of_insurance, 2)); num("RatioCalPi", f(cp.price_of_insurance, 2)); num("RatioCalGrid", f(cg.price_of_insurance, 2))
num("PredRatioCal", f(np.sqrt(cp.psi / cg.psi), 2)); num("RoundCal", f(100 * (co.psi_rounded / co.psi - 1), 2))
num("CalOptSupport", ", ".join(so)); num("CalNaiveSupport", ", ".join(sn))
cpo = row("calendar", "predictive", 0.0)
num("PredRmsCalOpt", f(100 * np.sqrt(cpo.psi), 1)); num("PredRmsCalGrid", f(100 * np.sqrt(row("calendar", "predictive_realized_S2a_grid").psi), 1))
num("PredRmsCalPi", f(100 * np.sqrt(row("calendar", "predictive_realized_S2b_piOED").psi), 1))
num("PredRatioNaiveCal", f(row("calendar", "predictive_naive_info").price_of_insurance, 2))
num("CalPredSupport", ", ".join(support("calendar", "predictive_rho0.00_w")[0]))

zo, zn = row("cycle", "pi", 0.0), row("cycle", "pi_naive_info")
zp, zg = row("cycle", "pi_realized_S2b_piOED"), row("cycle", "pi_realized_S2a_cLH")
write_table("design_cyc", "@{}lrrr@{}", ["Design for 36 new cells", "$\\mathrm{Var}(e_2)+\\mathrm{Var}(e_3)$", "$\\div$ optimum", "Information about $\\gamma$"], [
    [f"Optimum, per-cell information ({int(zo.n_support)} conditions)", sci(zo.psi), "1.00", sci(zo.discrepancy_info)],
    ["Optimum rounded to whole cells", sci(zo.psi_rounded), f(zo.psi_rounded / zo.psi, 3), ""],
    ["Optimum under naive information", sci(zn.psi), f(zn.price_of_insurance, 2), sci(zn.discrepancy_info, 1)],
    ["Realized S2b pi-OED arm (36 cells)", sci(zp.psi), f(zp.price_of_insurance, 2), sci(zp.discrepancy_info, 1)],
    ["Realized S2a cLH arm (36 cells)", sci(zg.psi), f(zg.price_of_insurance, 2), sci(zg.discrepancy_info, 1)]])
num("RatioCycNaive", f(zn.price_of_insurance, 2)); num("RatioCycPi", f(zp.price_of_insurance, 2)); num("RatioCycGrid", f(zg.price_of_insurance, 2))
num("PredRatioCyc", f(np.sqrt(zp.psi / zg.psi), 2)); num("RoundCyc", f(100 * (zo.psi_rounded / zo.psi - 1), 2))
num("DetOptOverPi", f(zo.discrepancy_info / zp.discrepancy_info, 0)); num("DetGridOverPi", f(zg.discrepancy_info / zp.discrepancy_info, 1))
num("CycOptNSupport", int(zo.n_support))
zpo = row("cycle", "predictive", 0.0)
num("PredRmsCycOpt", f(100 * np.sqrt(zpo.psi), 1)); num("PredRmsCycGrid", f(100 * np.sqrt(row("cycle", "predictive_realized_S2a_cLH").psi), 1))
num("PredRmsCycPi", f(100 * np.sqrt(row("cycle", "predictive_realized_S2b_piOED").psi), 1))
num("PredRatioNaiveCyc", f(row("cycle", "predictive_naive_info").price_of_insurance, 2))

rhos = [0.0, 0.3, 0.5, 0.7, 0.9]
rows = []
for arm, armname in (("calendar", "Storage"), ("cycle", "Cycling")):
    for tgt, tname in (("pi", "paper's target"), ("predictive", "predictive")):
        rows.append([armname, tname] + [f(row(arm, tgt, r).price_of_insurance, 3) for r in rhos])
write_table("price", "@{}llrrrrr@{}", ["Arm", "Target", "$\\rho=0$", "0.3", "0.5", "0.7", "0.9"], rows, midrules=(2,))
num("PriceCalHalf", f(row("calendar", "pi", 0.5).price_of_insurance, 3)); num("PriceCalSeven", f(row("calendar", "pi", 0.7).price_of_insurance, 2))
num("PriceCalNine", f(row("calendar", "pi", 0.9).price_of_insurance, 2)); num("PriceCycNine", f(row("cycle", "pi", 0.9).price_of_insurance, 3))
num("PricePredCalNine", f(row("calendar", "predictive", 0.9).price_of_insurance, 2)); num("PricePredCycNine", f(row("cycle", "predictive", 0.9).price_of_insurance, 3))
num("CalSevenNSupport", int(row("calendar", "pi", 0.7).n_support))

rows = []
for lab, col in (("Paper's target, per-cell information", "pi_rho0.00_w"), ("Paper's target, naive information", "pi_naive_info_w"),
                 ("Predictive target, per-cell information", "predictive_rho0.00_w"), ("Paper's target, $\\rho=0.9$", "pi_rho0.90_w")):
    a, _ = support("calendar", col); b, nb = support("cycle", col, top=5)
    more = f" (+{nb - 5} more)" if nb > 5 else ""
    rows.append([lab, "\\newline ".join(a), "\\newline ".join(b) + more])
write_table("alloc", "@{}p{3.2cm}p{4.0cm}p{8.2cm}@{}",
            ["Design", "Storage, 12 cells ($T$ / SoC)", "Cycling, 36 cells ($T$ / SoC / $C_{\\mathrm{ch}}$ / $C_{\\mathrm{dch}}$ / DoD)"], rows,
            midrules=(1, 2, 3))

# ------------------------------------------------------------------ write macros
body = "% Generated by draft/scripts/make_numbers.py from results/. Do not edit.\n"
body += "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in sorted(macros.items()))
(OUT / "numbers.tex").write_text(body)
print(f"wrote {len(macros)} macros and {len(list(OUT.glob('tab_*.tex')))} tables to {OUT}")
