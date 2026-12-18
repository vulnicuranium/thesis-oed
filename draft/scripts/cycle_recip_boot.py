"""Within-condition cell bootstrap of the cycle-model rate exponents and of their reciprocals.

Python cross-check behind the reciprocal figure and the reciprocal SDs quoted in the draft. Fits the published
cycle form (free amplitude, entry-test reference, total loss, no outlier removal) to Case 2 (S1 + S2a cLH) and
Case 3 (S1 + S2b pi-OED), resamples whole cells with replacement inside each test condition, and stores the
bootstrap draws of the charge- and discharge-rate exponents.

Usage (repo root):
    python draft/scripts/cycle_recip_boot.py data/processed/capacity_rpt.parquet 400 draft/generated/cycle_recip_boot.json
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

T_REF = 296.15                                   # K
START = (np.log(0.03), 2500, 1, 0, -0.05, 0.1, 0.6)
CASES = ((2, [(1, "cLH"), (2, "cLH")]), (3, [(1, "cLH"), (2, "pi")]))


def load(path):
    """Regular check-ups of the cycle cells with loss measured from the entry test at 23 degC."""
    cap = pd.read_parquet(path)
    a = cap[(cap.type == "z") & (cap.n_dis_rows > 0)].copy()
    reg = a[a.kind.isin(["CU", "exCU"])].copy()
    entry = a[a.kind == "ET_T23"].groupby("cell_id").Q_Ah.first()
    reg["loss"] = 1 - reg.Q_Ah / reg.cell_id.map(entry)
    reg = reg[(reg.EFC > 1) & reg.loss.notna()]
    reg["cond"] = reg.stage.astype(str) + "_" + reg.sampling + "_" + reg.tp.astype(str)
    return reg


def arms(d, keep):
    return d[np.array([(s, p) in keep for s, p in zip(d.stage, d.sampling)])].reset_index(drop=True)


def columns(d):
    return (d.amb_temp_tp.values.astype(float), d.soc_max_tp.values, d.c_ch_tp.values, d.c_dch_tp.values, d.dod_tp.values,
            d.EFC.values, d.loss.values)


def predict(p, T, soc, cch, cdch, dod, efc):
    return (np.exp(p[0]) * np.exp(-p[1] * (1 / (T + 273.15) - 1 / T_REF)) * (soc / 0.5) ** p[2] * (cch / 0.5) ** p[3]
            * (cdch / 1.0) ** p[4] * (dod / 0.4) ** p[5] * (efc / 1000) ** p[6])


def fit(cols, x0):
    T, soc, cch, cdch, dod, efc, y = cols
    return least_squares(lambda p: predict(p, T, soc, cch, cdch, dod, efc) - y, x0, x_scale=(1, 1000, 1, 1, 1, 1, 1)).x


def main(path, B, out_path):
    rng = np.random.default_rng(11)
    reg = load(path)
    out = {}
    for case, keep in CASES:
        d = arms(reg, keep)
        cols = columns(d)
        est = fit(cols, START)
        cell, cond = d.cell_id.values, d.cond.values
        rows_of = {g: np.where(cell == g)[0] for g in np.unique(cell)}
        cells_in = {g: np.unique(cell[cond == g]) for g in np.unique(cond)}
        draws = []
        for _ in range(B):
            idx = np.concatenate([rows_of[g] for cc in cells_in.values() for g in rng.choice(cc, len(cc))])
            try:
                draws.append(fit(tuple(v[idx] for v in cols), est))
            except Exception:
                pass                              # a failed refit is dropped, not replaced
        D = np.array(draws)
        out[case] = {"est": est.tolist(), "cch": D[:, 3].tolist(), "cdch": D[:, 4].tolist()}
        for name, j in (("Cch", 3), ("Cdch", 4)):
            e = D[:, j]
            print(f"case {case} {name}: e = {est[j]:.4f}, SD(e) = {e.std(ddof=1):.4f}, SD(1/e) = {(1 / e).std(ddof=1):.1f}, "
                  f"share |e| < 0.01 = {(np.abs(e) < 0.01).mean():.3f}")
    json.dump(out, open(out_path, "w"))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3])
