#!/usr/bin/env python3
"""P18 step 1: leave-one-cohort-out context for T1. Reads only the four existing diet panels (not GSE197285).
For each cohort left out: core from the other three (same sign at FDR < 0.05 in all three; also >= 2 of 3 with
none opposite), BH inside U4; share of those genes whose d in the left-out cohort has the same sign."""
import json, numpy as np, pandas as pd
from replib import HERE, load_diff, panel_stats
DIET = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose"]
X = {p: load_diff(p, "baseline_to_end") for p in DIET}
U4 = sorted(set.intersection(*[set(x.index) for x in X.values()]))
d = pd.DataFrame(index=U4); q = pd.DataFrame(index=U4)
for p in DIET:
    d[p], _, q[p] = panel_stats(X[p].loc[U4].to_numpy(float))
sig = q < 0.05; out = {}
for p in DIET:
    r = [x for x in DIET if x != p]; up, dn = (sig[r] & (d[r] > 0)).sum(axis=1), (sig[r] & (d[r] < 0)).sum(axis=1)
    for lab, m_up, m_dn in [("3_of_3", up == 3, dn == 3), ("2_of_3", (up >= 2) & (dn == 0), (dn >= 2) & (up == 0))]:
        s = np.where(m_up, 1, np.where(m_dn, -1, 0)); k = s != 0
        out[f"{p}|{lab}"] = {"genes": int(k.sum()), "same_sign_share": float((np.sign(d[p].to_numpy()[k]) == s[k]).mean()), "n_left_out": X[p].shape[1]}
json.dump(out, open(HERE / "p18_step1.json", "w"), indent=1)
for k, v in out.items(): print(k, v["genes"], round(v["same_sign_share"], 3), v["n_left_out"])
