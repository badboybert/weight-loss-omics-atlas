#!/usr/bin/env python
"""Revision R1, K10 (2026-12-10): two intervals the figure legends (C16) ask for and no file held.
 1. Fig. 5a: Spearman correlation of standardized change between the two Vink arms (LCD, VLCD; 24 each), 95% interval
    = estimate +/- 1.96 SD over B participant-bootstrap draws (both arms resampled), as in p7_diff.py.
 2. Fig. 3c: GSE70529 (n = 9) against the 2-year (and 5-year) bypass response, same interval (both cohorts resampled).
Gene set: the P12 universe (11,475). Deterministic (seed SEED + 1010). Output: k10_rows.json"""
import json, numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff
B = 1000; rng = np.random.default_rng(SEED + 1010)
U = pd.read_csv(HERE / "p12_universe.txt")["gene"]
def L(p, c, U=U):
    return load_diff(p, c).loc[U].to_numpy(float)
dstat = lambda M: M.mean(axis=1) / M.std(axis=1, ddof=1)
sp = lambda a, b: float(stats.spearmanr(a, b)[0])
rs = lambda M: M[:, rng.integers(0, M.shape[1], M.shape[1])]
def pair(A, Bm):
    est = sp(dstat(A), dstat(Bm)); dr = np.array([sp(dstat(rs(A)), dstat(rs(Bm))) for _ in range(B)]); sd = float(dr.std(ddof=1))
    return {"n_a": A.shape[1], "n_b": Bm.shape[1], "rho": est, "lo": est - 1.96 * sd, "hi": est + 1.96 * sd, "boot_sd": sd, "boot_mean": float(dr.mean()),
            "pct_lo": float(np.percentile(dr, 2.5)), "pct_hi": float(np.percentile(dr, 97.5)), "B": B, "genes": int(A.shape[0])}
U9 = sorted(set(U) & set(load_diff("gse70529_adipose", "baseline_to_end").index))  # as p16_step2.py: universe genes on the GSE70529 array
out = {"vink_lcd_vs_vlcd": pair(L("gse77962_adipose", "baseline_to_end_LCD"), L("gse77962_adipose", "baseline_to_end_VLCD")),
       "gse70529_vs_bypass_2y": pair(L("gse70529_adipose", "baseline_to_end", U9), L("gse199063_adipose", "baseline_to_end", U9)),
       "gse70529_vs_bypass_5y": pair(L("gse70529_adipose", "baseline_to_end", U9), L("gse199063_adipose", "baseline_to_year5", U9))}
json.dump(out, open(HERE / "k10_rows.json", "w"), indent=1); print(json.dumps(out, indent=1))
