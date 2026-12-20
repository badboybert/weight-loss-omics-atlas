#!/usr/bin/env python3
"""P18 step 2: the pre-specified tests T1-T4 in GSE197285 (DECISIONS.md, P18). Run after step 1 is logged.
usage: python p18_step2.py [suffix]   suffix "" (primary), "_all", "_strict"
Intervals: participants resampled (2,000 draws; T3 1,000 draws of both cohorts); estimate +/- 1.96 bootstrap SD
(replib convention), percentile interval also kept. Output: p18_step2<suffix>.json, p18_genes<suffix>.tsv"""
import sys, json, numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats, bh
suf = sys.argv[1] if len(sys.argv) > 1 else ""
core = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t").set_index("gene"); assert len(core) == 584
D = load_diff("gse197285_adipose", "baseline_to_end" + suf); C = load_diff("gse197285_adipose", "baseline_to_end_control" + suf)
arm = pd.read_csv(HERE / "effects" / f"gse197285_adipose__baseline_to_end{suf}.pairs.tsv", sep="\t").set_index("participant").arm.loc[D.columns]
cg = [g for g in core.index if g in D.index]; s = np.where(core.loc[cg, "direction"] == "up", 1, -1)
Dc, Cc = D.loc[cg].to_numpy(float), C.loc[cg].to_numpy(float)
rng = np.random.default_rng(SEED + 180)
share = lambda M: float((np.sign(M.mean(axis=1)) == s).mean())
def welch_sign(A, B):
    t = (A.mean(1) - B.mean(1)) / np.sqrt(A.var(1, ddof=1) / A.shape[1] + B.var(1, ddof=1) / B.shape[1]); return float((np.sign(t) == s).mean())
def ci(est, draws):
    draws = np.array(draws); sd = draws.std(ddof=1)
    return {"estimate": est, "lo": est - 1.96 * sd, "hi": est + 1.96 * sd, "pct_lo": float(np.percentile(draws, 2.5)), "pct_hi": float(np.percentile(draws, 97.5)), "boot_mean": float(draws.mean())}
nd, nc = Dc.shape[1], Cc.shape[1]; b1, b2, b3 = [], [], []
for _ in range(2000):
    i, j = rng.integers(0, nd, nd), rng.integers(0, nc, nc)
    b1.append(share(Dc[:, i])); b2.append(share(Cc[:, j])); b3.append(welch_sign(Dc[:, i], Cc[:, j]))
out = {"suffix": suf, "n_diet": nd, "n_control": nc, "arms": arm.value_counts().to_dict(), "core_measured": len(cg),
       "T1_diet_share": ci(share(Dc), b1), "T2_control_share": ci(share(Cc), b2), "T2_contrast_share": ci(welch_sign(Dc, Cc), b3)}
dd, pp, qq = panel_stats(D.to_numpy(float)); dfull = pd.Series(dd, index=D.index); qfull = pd.Series(qq, index=D.index)
dC, pC, qC = panel_stats(C.to_numpy(float))
out["T1_same_sign_fdr05"] = int(((np.sign(dfull[cg]) == s) & (qfull[cg] < 0.05)).sum()); out["T1_opposite_fdr05"] = int(((np.sign(dfull[cg]) != s) & (qfull[cg] < 0.05)).sum())
out["genes_fdr05_diet"] = int((qq < 0.05).sum()); out["genes_fdr05_control"] = int((qC < 0.05).sum()); out["genes"] = len(D)
for a in sorted(arm.unique()):
    M = Dc[:, (arm == a).to_numpy()]; out[f"T1_arm_{a}"] = {"n": M.shape[1], "share": share(M)}
# T3: correlation with the bypass 2-year response over the P12 universe
U = sorted(set(pd.read_csv(HERE / "p12_universe.txt")["gene"]) & set(D.index))
B = load_diff("gse199063_adipose", "baseline_to_end").loc[U].to_numpy(float); DU = D.loc[U].to_numpy(float)
sp = lambda A, Bm: float(np.corrcoef(stats.rankdata(panel_stats(A)[0]), stats.rankdata(panel_stats(Bm)[0]))[0, 1])
b = []
for _ in range(1000):
    b.append(sp(DU[:, rng.integers(0, nd, nd)], B[:, rng.integers(0, B.shape[1], B.shape[1])]))
out["T3_rho_bypass_2y"] = ci(sp(DU, B), b); out["T3_universe"] = len(U); out["T3_n_bypass"] = B.shape[1]
CU = C.loc[U].to_numpy(float); out["T3_control_rho_bypass_2y"] = sp(CU, B)
# T4: five-cohort core
DIET = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose"]
X = {p: load_diff(p, "baseline_to_end") for p in DIET}; X["gse197285_adipose"] = D
U5 = sorted(set.intersection(*[set(x.index) for x in X.values()])); d5 = pd.DataFrame(index=U5); q5 = pd.DataFrame(index=U5)
for p in X: d5[p], _, q5[p] = panel_stats(X[p].loc[U5].to_numpy(float))
sg = q5 < 0.05; up, dn = (sg & (d5 > 0)).sum(axis=1), (sg & (d5 < 0)).sum(axis=1)
c5 = set(d5.index[((up >= 4) & (dn == 0)) | ((dn >= 4) & (up == 0))]); c3 = set(d5.index[((up >= 3) & (dn == 0)) | ((dn >= 3) & (up == 0))])
out["T4"] = {"universe_U5": len(U5), "core_4_of_5": len(c5), "overlap_with_584": len(c5 & set(core.index)), "core_584_in_U5": len(set(core.index) & set(U5)),
             "core_3_of_5": len(c3), "overlap_3_of_5_with_584": len(c3 & set(core.index))}
enz = ["ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP"]
out["enzymes"] = {g: {"d": float(dfull[g]), "q": float(qfull[g]), "mean_log2": float(D.loc[g].mean())} for g in enz if g in D.index}
json.dump(out, open(HERE / f"p18_step2{suf}.json", "w"), indent=1)
pd.DataFrame({"gene": cg, "core_direction": core.loc[cg, "direction"].values, "d_diet": dfull[cg].values, "q_diet": qfull[cg].values,
              "d_control": pd.Series(dC, index=C.index)[cg].values}).to_csv(HERE / f"p18_genes{suf}.tsv", sep="\t", index=False)
r = lambda v: {k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items()} if isinstance(v, dict) else v
for k, v in out.items(): print(k, r(v))
