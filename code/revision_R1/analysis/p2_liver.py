#!/usr/bin/env python3
"""Revision R1, P2: liver (GSE83452), diet route versus surgery route, as a within-tissue intervention comparison.
Statistics as P12 (replib.agree; participants of both routes resampled, B draws). Universe: all liver genes.
Context: agreement between disjoint halves of ONE route (S splits), so the between-route value has a ceiling at a
comparable size; and each route downsampled is not needed (routes are 28 and 25).
Sensitivity: without the two pairs flagged by one identity method only (L62_116 diet, L230_244 surgery).
Output: p2_liver.tsv, p2_liver.meta.json
"""
import json
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff, agree, panel_stats, fingerprint

B, S = 1000, 200
rng = np.random.default_rng(SEED + 2)
Dd, Ds = load_diff("gse83452_liver", "baseline_to_end_diet"), load_diff("gse83452_liver", "baseline_to_end_surgery")
assert list(Dd.index) == list(Ds.index)
FLAG = ["L62_116", "L230_244"]
rows = []
for lab, a, b in (("all pairs", Dd, Ds), ("without the two flagged pairs", Dd.drop(columns=[c for c in FLAG if c in Dd]), Ds.drop(columns=[c for c in FLAG if c in Ds]))):
    A, Bm = a.to_numpy(float), b.to_numpy(float)
    for nm, x, y in (("diet -> surgery", A, Bm), ("surgery -> diet", Bm, A)):
        rows.append({"set": lab, "comparison": nm, **agree(x, y, B, rng)})
    if lab == "all pairs":
        for nm, x in (("diet, half vs half", A), ("surgery, half vs half", Bm)):
            acc = []
            for _ in range(S):
                perm = rng.permutation(x.shape[1]); h = x.shape[1] // 2
                acc.append(agree(x[:, perm[:h]], x[:, perm[h:]]))
            acc = pd.DataFrame(acc)
            rows.append({"set": lab, "comparison": nm, "n_disc": x.shape[1] // 2, "n_rep": x.shape[1] - x.shape[1] // 2, "n_genes": x.shape[0],
                         "k_disc_fdr05": float(acc.k_disc_fdr05.median()), "rho": float(acc.rho.median()),
                         "rho_lo": float(acc.rho.quantile(0.025)), "rho_hi": float(acc.rho.quantile(0.975)),
                         "same_sign": float(acc.same_sign.median()), "splits_with_discovery_genes": int(acc.same_sign.notna().sum())})
t = pd.DataFrame(rows); t.to_csv(HERE / "p2_liver.tsv", sep="\t", index=False)
full = {r: int((panel_stats(x.to_numpy(float))[2] < 0.05).sum()) for r, x in (("diet", Dd), ("surgery", Ds))}
dd, ds = panel_stats(Dd.to_numpy(float))[0], panel_stats(Ds.to_numpy(float))[0]
mag = {"median_abs_standardized_change": {"diet": float(np.median(np.abs(dd))), "surgery": float(np.median(np.abs(ds)))},
       "median_abs_mean_log2_change": {"diet": float(np.median(np.abs(Dd.mean(axis=1)))), "surgery": float(np.median(np.abs(Ds.mean(axis=1))))}}
json.dump({"n": {"diet": Dd.shape[1], "surgery": Ds.shape[1]}, "genes": Dd.shape[0], "fdr05_full": full, "magnitude": mag, "B": B, "S": S,
           "fingerprint": fingerprint([("gse83452_liver", "baseline_to_end_diet"), ("gse83452_liver", "baseline_to_end_surgery")])},
          open(HERE / "p2_liver.meta.json", "w"), indent=1)
print(full, mag); print(t.round(3).to_string())
