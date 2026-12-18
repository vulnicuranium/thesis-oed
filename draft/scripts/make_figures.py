"""Plain matplotlib figures for the thesis draft, drawn from the result files.

Reads results/{repro,c2,c3}/*.csv and draft/generated/cycle_recip_boot.json; writes PNGs to draft/figs/.
Usage (repo root):  python draft/scripts/make_figures.py
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
GEN = ROOT / "draft" / "generated"
FIG = ROOT / "draft" / "figs"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcdefaults()

ORDER = ["fisher", "boot_residual", "sandwich", "wild", "boot_pooled", "boot_within"]
NAMES = {"fisher": "Fisher", "boot_residual": "residual bootstrap", "sandwich": "sandwich (CR1)", "wild": "wild cluster bootstrap",
         "boot_pooled": "cell bootstrap, pooled", "boot_within": "cell bootstrap, within condition"}
SHORT = ["Fisher", "resid.", "sandwich", "wild", "pooled", "within"]

# Storage: ratio of SD(theta0), Case 3 over Case 2, under each uncertainty method
cal = pd.read_csv(RES / "repro/sd_by_method_calendar.csv")
t = cal[cal.param == "theta0_K"].pivot(index="method", columns="case", values="sd")
ratio = t[3] / t[2]
fig, ax = plt.subplots(figsize=(6.4, 3.4))
ax.barh([NAMES[k] for k in ORDER][::-1], [ratio[k] for k in ORDER][::-1])
ax.axvline(1.0, color="k", lw=1)
ax.axvline(0.717, color="r", ls="--", lw=1)
ax.text(0.717, 5.62, "published 0.72", color="r", ha="center", fontsize=9)
for i, k in enumerate(ORDER[::-1]):
    ax.text(ratio[k] + 0.02, i, f"{ratio[k]:.2f}", va="center")
ax.set_xlabel("SD(theta0): Case 3 (S1 + pi-OED) / Case 2 (S1 + grid)")
ax.set_xlim(0, 1.35)
ax.set_ylim(-0.6, 6.0)
fig.tight_layout()
fig.savefig(FIG / "fig_gain_by_method.png", dpi=200)
plt.close(fig)

# Cycling: SD of the two rate exponents in Case 2 and Case 3 under each method
cyc = pd.read_csv(RES / "repro/sd_by_method_cycle.csv")
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.4), sharey=True)
for ax, (par, lab) in zip(axs, (("theta2_Cch", "charge-rate exponent e2"), ("theta3_Cdch", "discharge-rate exponent e3"))):
    tt = cyc[cyc.param == par].pivot(index="method", columns="case", values="sd")
    x, w = np.arange(len(ORDER)), 0.38
    ax.bar(x - w / 2, [tt.loc[k, 2] for k in ORDER], w, label="Case 2 (S1 + cLH)")
    ax.bar(x + w / 2, [tt.loc[k, 3] for k in ORDER], w, label="Case 3 (S1 + pi-OED)")
    ax.set_xticks(x, SHORT, rotation=30)
    ax.set_title("SD of " + lab)
    ax.grid(axis="y", alpha=0.3)
axs[0].set_ylabel("SD of exponent")
axs[0].legend()
fig.tight_layout()
fig.savefig(FIG / "fig_cycle_sd.png", dpi=200)
plt.close(fig)

# Cycling: bootstrap draws of the discharge-rate exponent and of its reciprocal
boot = json.loads((GEN / "cycle_recip_boot.json").read_text())
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.4))
for case, col in (("2", "C0"), ("3", "C1")):
    e = np.array(boot[case]["cdch"])
    r = 1 / e
    axs[0].hist(e, bins=40, alpha=0.6, color=col, label=f"Case {case}: SD = {e.std(ddof=1):.3f}")
    axs[1].hist(np.clip(r, -150, 50), bins=np.linspace(-150, 50, 60), alpha=0.6, color=col, label=f"Case {case}: SD = {r.std(ddof=1):.0f}")
axs[0].axvline(0, color="k", lw=1)
axs[0].set_xlabel("discharge-rate exponent e3 (bootstrap draws)")
axs[0].set_ylabel("count")
axs[0].set_title("Exponent")
axs[0].legend()
axs[1].set_xlabel("1 / e3 (draws outside [-150, 50] piled at the edges)")
axs[1].set_title("Reciprocal")
axs[1].legend()
fig.tight_layout()
fig.savefig(FIG / "fig_recip_hist.png", dpi=200)
plt.close(fig)

# Coverage by parameter when the model is correct
cov = pd.read_csv(RES / "c2/coverage_s1_wellspec_vs_misspec.csv")
v = cov[cov.scenario == "wellspec"]
fig, ax = plt.subplots(figsize=(7.2, 3.6))
x, w = np.arange(len(v)), 0.27
ax.bar(x - w, v.cov_fisher, w, label="Fisher")
ax.bar(x, v.cov_bootpct, w, label="cell bootstrap (percentile)")
ax.bar(x + w, v.cov_mixed, w, label="mixed model")
ax.axhline(0.95, color="k", ls="--", lw=1)
ax.set_xticks(x, v.param, rotation=30)
ax.set_ylabel("coverage of nominal 95% CI")
ax.set_ylim(0, 1.05)
ax.grid(axis="y", alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3, fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "fig_coverage.png", dpi=200)
plt.close(fig)

# Designs scored with per-cell information, relative to the optimum
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.2))
for ax, arm, ctrl, title in ((axs[0], "calendar", "S2a_grid", "Storage (12 cells), Var(theta0)"),
                             (axs[1], "cycle", "S2a_cLH", "Cycling (36 cells), Var(e2) + Var(e3)")):
    s = pd.read_csv(RES / f"c3/{arm}_sdp_sweep.csv").set_index("target")
    vals = [1.0, s.loc["pi_naive_info", "price_of_insurance"], s.loc["pi_realized_S2b_piOED", "price_of_insurance"],
            s.loc["pi_realized_" + ctrl, "price_of_insurance"]]
    ax.bar(["optimum", "naive-info\noptimum", "realized\npi-OED", "realized\ncontrol"], vals)
    for i, val in enumerate(vals):
        ax.text(i, val + 0.03 * max(vals), f"{val:.2f}", ha="center")
    ax.set_title(title)
    ax.set_ylim(0, max(vals) * 1.15)
axs[0].set_ylabel("criterion / optimum")
fig.tight_layout()
fig.savefig(FIG / "fig_designs.png", dpi=200)
plt.close(fig)
print("wrote figures to", FIG)
