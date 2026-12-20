#!/usr/bin/env python3
"""Revision R1, P14 (with the D22 amendment): what a cohort of n participants recovers.
GSE141221 (211 participants, baseline -> end of diet), P12 gene universe. For each size n and each of S draws:
n participants drawn without replacement = the 'new cohort'; the remaining 211 - n = the reference (disjoint, so
no participant is on both sides). Statistics, all as in replib:
  k_fdr05          genes at FDR < 0.05 in the new cohort
  rho              Spearman of standardized change, new cohort vs reference
  rho_magnitude    Spearman of |standardized change|
  same_direction   among the new cohort's FDR < 0.05 genes, share with the reference's sign (nan if none)
  recovered_sig    share of the reference's FDR < 0.05 genes that are FDR < 0.05 with the same sign in the new cohort
  recovered_dir    share of the reference's FDR < 0.05 genes with the same sign in the new cohort
Sizes: 9, 12, 16 (the small panels, D22) and 22, 25, 48, 49 (the other adipose panels).
Output: p14_draws.tsv (checkpointed per size; re-run skips finished sizes), p14_summary.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

SIZES, S = [9, 12, 16, 22, 25, 48, 49], 200
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist()
D = load_diff("gse141221_adipose", "baseline_to_end").loc[uni].to_numpy(float); N = D.shape[1]
out = HERE / "p14_draws.tsv"
done = set(pd.read_csv(out, sep="\t")["n"]) if out.exists() else set()
for n in SIZES:
    if n in done:
        continue
    rng = np.random.default_rng(SEED + 1400 + n); rows = []
    for s in range(S):
        perm = rng.permutation(N); a, b = perm[:n], perm[n:]
        da, _, qa = panel_stats(D[:, a]); db, _, qb = panel_stats(D[:, b])
        disc, ref = qa < 0.05, qb < 0.05
        same = np.sign(da) == np.sign(db)
        rows.append({"n": n, "draw": s, "n_reference": len(b), "k_fdr05": int(disc.sum()), "k_reference": int(ref.sum()),
                     "rho": float(stats.spearmanr(da, db)[0]), "rho_magnitude": float(stats.spearmanr(np.abs(da), np.abs(db))[0]),
                     "same_direction": float(same[disc].mean()) if disc.any() else np.nan,
                     "recovered_sig": float((same & disc)[ref].mean()), "recovered_dir": float(same[ref].mean())})
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False, mode="a", header=not out.exists())
    print("size", n, "done", flush=True)
dr = pd.read_csv(out, sep="\t")
assert dr.groupby("n").size().eq(S).all() and set(dr.n) == set(SIZES)
rows = []
for n, g in dr.groupby("n"):
    for c in ("k_fdr05", "rho", "rho_magnitude", "same_direction", "recovered_sig", "recovered_dir"):
        q = np.nanpercentile(g[c], [50, 2.5, 97.5])
        rows.append({"n": n, "statistic": c, "median": q[0], "lo": q[1], "hi": q[2], "draws_defined": int(g[c].notna().sum())})
pd.DataFrame(rows).to_csv(HERE / "p14_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).pivot(index="n", columns="statistic", values="median").round(3).to_string())
