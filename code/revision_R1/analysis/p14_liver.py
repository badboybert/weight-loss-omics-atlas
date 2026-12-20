#!/usr/bin/env python3
"""Revision R1, P14 remainder: liver panel (GSE83452, 53 pairs, both routes) downsampled to n = 22 against the
disjoint remaining 31; 200 draws; same statistics as p14_downsample.py. All liver genes. Output: p14_liver.tsv"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

D = load_diff("gse83452_liver", "baseline_to_end").to_numpy(float); N = D.shape[1]; assert N == 53
rng = np.random.default_rng(SEED + 1422); rows = []
for s in range(200):
    perm = rng.permutation(N); a, b = perm[:22], perm[22:]
    da, _, qa = panel_stats(D[:, a]); db, _, qb = panel_stats(D[:, b]); disc = qa < 0.05
    rows.append({"k_fdr05": int(disc.sum()), "k_reference": int((qb < 0.05).sum()), "rho": float(stats.spearmanr(da, db)[0]),
                 "same_direction": float((np.sign(da) == np.sign(db))[disc].mean()) if disc.any() else np.nan})
t = pd.DataFrame(rows); t.to_csv(HERE / "p14_liver.tsv", sep="\t", index=False)
print("genes", D.shape[0], "full-panel FDR<0.05", int((panel_stats(D)[2] < 0.05).sum())); print(t.describe().loc[["50%", "min", "max"]].round(3).to_string(), "\ndraws with none:", int((t.k_fdr05 == 0).sum()))
