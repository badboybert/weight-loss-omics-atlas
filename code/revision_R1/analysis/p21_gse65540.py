#!/usr/bin/env python3
"""P21 (D64): lipogenic-enzyme and respiratory-chain readouts in GSE65540 (Poitou 2015; adipose, 3 months after
bariatric surgery). Rule committed before the series was downloaded (repo 9e641ae).
A. d (mean within-person log2 change / its SD) for FASN, ACACA, ACLY, ELOVL6 (SCD, LEP descriptive), and the mean d
   of the four enzymes; 2,000 participant resamples (seed SEED+30). Interval: estimate +/- 1.96 SD of the resamples
   (the rule of replib); the percentile interval is given beside it.
B. per participant: mean log2 change of the Reactome "Respiratory Electron Transport" genes minus the mean log2
   change of all measured genes; mean with a t interval (the P19 statistic).
Output p21_gse65540.json."""
import json
import numpy as np
from scipy import stats
from replib import HERE, SEED, load_diff
from p19_oxphos import gset
D = load_diff("gse65540_adipose", "baseline_to_post"); n = D.shape[1]; B = 2000
ENZ = ["FASN", "ACACA", "ACLY", "ELOVL6"]; ALL = ENZ + ["SCD", "LEP"]; assert all(g in D.index for g in ALL), [g for g in ALL if g not in D.index]
X = D.loc[ALL].to_numpy(float)
dfun = lambda M: M.mean(axis=1) / M.std(axis=1, ddof=1)
d = dfun(X); rng = np.random.default_rng(SEED + 30)
bt = np.array([dfun(X[:, rng.integers(0, n, n)]) for _ in range(B)])
def iv(est, draws): sd = float(np.std(draws, ddof=1)); return {"estimate": float(est), "lo": float(est - 1.96 * sd), "hi": float(est + 1.96 * sd), "pct_lo": float(np.percentile(draws, 2.5)), "pct_hi": float(np.percentile(draws, 97.5))}
out = {"n": n, "resamples": B, "seed": SEED + 30, "genes_measured": int(D.shape[0]), "procedure": "bypass 15, banding 7 (pairs used: all 22)"}
out["A"] = {g: {**iv(d[i], bt[:, i]), "mean_log2_change": float(X[i].mean()), "p_paired_t": float(stats.ttest_1samp(X[i], 0).pvalue)} for i, g in enumerate(ALL)}
m4 = iv(d[:4].mean(), bt[:, :4].mean(axis=1)); out["A"]["mean_d_four_enzymes"] = m4
out["A"]["reading"] = "lower, as at the end of the diets" if m4["hi"] < 0 else "raised, as at two and five years after bypass" if m4["lo"] > 0 else "unclear"
out["A"]["reading_by_percentile_interval"] = "lower, as at the end of the diets" if m4["pct_hi"] < 0 else "raised, as at two and five years after bypass" if m4["pct_lo"] > 0 else "unclear"
out["A"]["mean_log2_change_four_enzymes"] = float(X[:4].mean())
G = gset("Reactome_Pathways_2024.gmt", "Respiratory Electron Transport"); S = D.loc[D.index.intersection(G)]
sc = S.mean(axis=0) - D.mean(axis=0); m = float(sc.mean()); sd = float(sc.std(ddof=1)); h = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
out["B"] = {"genes_in_set": len(G), "genes_measured": int(len(S)), "mean": m, "lo": m - h, "hi": m + h, "standardized": m / sd, "p": float(stats.ttest_1samp(sc, 0).pvalue),
            "share_genes_up_relative_to_all": float(((S.mean(axis=1) - float(D.to_numpy().mean())) > 0).mean()), "uncentred_mean": float(S.mean(axis=0).mean()),
            "reading": "lower, as after the diets" if m + h < 0 else "raised, as after bypass" if m - h > 0 else "unclear"}
# by procedure, descriptive only (not in the rule)
import pandas as pd
sm = pd.read_csv(HERE / "panels" / "gse65540_adipose.samples.tsv", sep="\t", dtype=str).drop_duplicates("participant").set_index("participant").loc[D.columns]
out["descriptive_by_procedure"] = {k: {"n": int((sm.procedure == k).sum()), "mean_log2_change_four_enzymes": float(D.loc[ENZ, (sm.procedure == k).values].to_numpy().mean()), "respiratory_centred_mean": float(sc[(sm.procedure == k).values].mean())} for k in sm.procedure.unique()}
json.dump(out, open(HERE / "p21_gse65540.json", "w"), indent=1); print(json.dumps(out, indent=1))
