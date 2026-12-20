#!/usr/bin/env python3
"""Revision R1, P16 (GSE70529 test), STEP 1 ONLY: identity screen of the GSE70529 arrays and the two reference
distributions. This script never computes a GSE70529 response or its correlation with bypass; it reads GSE70529
only for (a) the gene list that defines the universe U and (b) the identity screen.
Pre-specification: 03_ledger/DECISIONS.md, "addition P16" (logged before this script was written).
Output: p16_identity.tsv, p16_reference.tsv (1,000 draws), p16_step1.json
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

DRAWS, K = 1000, 9
rng = np.random.default_rng(SEED + 16)

# ---- identity screen (expression sex at every visit; person-specific genes) ----
e = pd.read_parquet(HERE / "panels" / "gse70529_adipose.expr.parquet")
sm = pd.read_csv(HERE / "panels" / "gse70529_adipose.samples.tsv", sep="\t").set_index("sample").loc[e.columns]
ygenes = [g for g in ("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY") if g in e.index]
assert len(ygenes) >= 5
# XIST has no row in the GEO annotation of this array (GPL6244.annot), so sex is read from Y-linked genes alone:
# their mean is bimodal; the cut is the midpoint of the largest gap between sorted array values.
ymean = e.loc[ygenes].mean().sort_values(); gap = ymean.diff().idxmax(); cut = (ymean[gap] + ymean.shift()[gap]) / 2
sm["y_gene_mean"] = e.loc[ygenes].mean().round(2)
sm["expr_sex"] = np.where(e.loc[ygenes].mean() > cut, "M", "F")
resid = e.drop(index=ygenes).copy()
for v, idx in sm.groupby("visit").groups.items():
    resid[list(idx)] = resid[list(idx)].sub(resid[list(idx)].mean(axis=1), axis=0)
top = resid.var(axis=1).sort_values(ascending=False).index[:2000]
C = np.corrcoef(resid.loc[top].to_numpy(float).T); np.fill_diagonal(C, np.nan)
C = pd.DataFrame(C, index=e.columns, columns=e.columns)
pid = sm["participant"]
sm["best_match_participant"] = [pid[C.loc[s].idxmax()] for s in C.index]
sm["best_match_is_own"] = sm["best_match_participant"] == pid
sm["mean_r_own"] = [C.loc[s, pid.index[(pid == pid[s]) & (pid.index != s)]].mean() for s in C.index]
sm["max_r_other"] = [C.loc[s, pid.index[pid != pid[s]]].max() for s in C.index]
sm.reset_index().to_csv(HERE / "p16_identity.tsv", sep="\t", index=False)
sex_per_person = sm.groupby("participant")["expr_sex"].agg(lambda x: "".join(sorted(set(x))))
ident = {"arrays": len(sm), "participants": int(pid.nunique()),
         "expression_sex_per_participant": sex_per_person.value_counts().to_dict(),
         "arrays_whose_best_match_is_own_participant": int(sm["best_match_is_own"].sum()),
         "y_gene_cut": float(cut), "largest_gap": float(ymean.diff().max()), "min_mean_r_own": float(sm["mean_r_own"].min()), "max_r_other": float(sm["max_r_other"].max())}

# ---- universe ----
u12 = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist()
U = sorted(set(u12) & set(e.index))

# ---- reference distributions ----
E = load_diff("gse77962_adipose", "baseline_to_end_all3"); S = load_diff("gse77962_adipose", "baseline_to_stable")
assert list(E.columns) == list(S.columns) and E.shape[1] == 46
E, S = E.loc[U].to_numpy(float), S.loc[U].to_numpy(float)
byp = {"2y": load_diff("gse199063_adipose", "baseline_to_end"), "5y": load_diff("gse199063_adipose", "baseline_to_year5")}
nb = {k: v.shape[1] for k, v in byp.items()}
assert nb["2y"] == 49
rb = {k: stats.rankdata(panel_stats(v.loc[U].to_numpy(float))[0]) for k, v in byp.items()}
sp = lambda d, r: float(np.corrcoef(stats.rankdata(d), r)[0, 1])
rows = []
for i in range(DRAWS):
    idx = rng.choice(46, K, replace=False)
    dE, dS = panel_stats(E[:, idx])[0], panel_stats(S[:, idx])[0]
    rows.append({"draw": i, "E_2y": sp(dE, rb["2y"]), "S_2y": sp(dS, rb["2y"]), "E_5y": sp(dE, rb["5y"]), "S_5y": sp(dS, rb["5y"])})
ref = pd.DataFrame(rows); ref.to_csv(HERE / "p16_reference.tsv", sep="\t", index=False)
out = {"universe_U": len(U), "p12_universe": len(u12), "draws": DRAWS, "k": K, "seed": SEED + 16,
       "bypass_n": nb, "identity": ident, "reference": {}}
for h in ("2y", "5y"):
    q = {c: {p: float(np.percentile(ref[f"{c}_{h}"], p)) for p in (2.5, 5, 50, 95, 97.5)} for c in ("E", "S")}
    q["E95_above_S5"] = bool(q["E"][95] > q["S"][5])
    q["share_of_draws_with_S_above_E_same_people"] = float((ref[f"S_{h}"] > ref[f"E_{h}"]).mean())
    q["share_of_S_draws_at_or_below_E95"] = float((ref[f"S_{h}"] <= q["E"][95]).mean())
    q["share_of_E_draws_at_or_above_S5"] = float((ref[f"E_{h}"] >= q["S"][5]).mean())
    out["reference"][h] = q
json.dump(out, open(HERE / "p16_step1.json", "w"), indent=1)
print(json.dumps(out, indent=1))
