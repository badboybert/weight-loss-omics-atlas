#!/usr/bin/env python3
"""Revision R1, P16 (GSE70529 test), STEP 2: the observed value, placed by the pre-set rule.
Run only after step 1 is in DECISIONS.md. Reads the step 1 reference draws (n = 9) unchanged. For the reading
without a participant (identity sensitivity) the reference draws are re-made at the matching size, own seed.
usage: python p16_step2.py [participant_to_drop ...]
Output: p16_step2.tsv (set, n, horizon, rho_obs, percentiles, outcome), p16_reference_n<k>.tsv when k != 9
"""
import sys
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

drop = sys.argv[1:]
e = pd.read_parquet(HERE / "panels" / "gse70529_adipose.expr.parquet")
U = sorted(set(pd.read_csv(HERE / "p12_universe.txt")["gene"]) & set(e.index))
G = load_diff("gse70529_adipose", "baseline_to_end").loc[U]
assert G.shape[1] == 9 and all(d in G.columns for d in drop)
byp = {"2y": load_diff("gse199063_adipose", "baseline_to_end"), "5y": load_diff("gse199063_adipose", "baseline_to_year5")}
rb = {k: stats.rankdata(panel_stats(v.loc[U].to_numpy(float))[0]) for k, v in byp.items()}
sp = lambda d, r: float(np.corrcoef(stats.rankdata(d), r)[0, 1])


def reference(k):
    if k == 9:
        return pd.read_csv(HERE / "p16_reference.tsv", sep="\t")
    f = HERE / f"p16_reference_n{k}.tsv"
    if not f.exists():
        E = load_diff("gse77962_adipose", "baseline_to_end_all3").loc[U].to_numpy(float)
        S = load_diff("gse77962_adipose", "baseline_to_stable").loc[U].to_numpy(float)
        rng = np.random.default_rng(SEED + 160 + k); rows = []
        for i in range(1000):
            idx = rng.choice(46, k, replace=False); dE, dS = panel_stats(E[:, idx])[0], panel_stats(S[:, idx])[0]
            rows.append({"draw": i, "E_2y": sp(dE, rb["2y"]), "S_2y": sp(dS, rb["2y"]), "E_5y": sp(dE, rb["5y"]), "S_5y": sp(dS, rb["5y"])})
        pd.DataFrame(rows).to_csv(f, sep="\t", index=False)
    return pd.read_csv(f, sep="\t")


def outcome(r, e95, s5):
    above_e, below_s = r > e95, r < s5
    if above_e and not below_s: return "consistent with the weight-stable state"
    if below_s and not above_e: return "consistent with the end-of-diet state"
    if above_e and below_s: return "between the two"
    return "not separable"


rows = []
sets = [("all 9", list(G.columns))] + ([(f"without {'+'.join(drop)}", [c for c in G.columns if c not in drop])] if drop else [])
for lab, cols in sets:
    d = panel_stats(G[cols].to_numpy(float))[0]; ref = reference(len(cols))
    for h in ("2y", "5y"):
        r = sp(d, rb[h]); E, S = ref[f"E_{h}"], ref[f"S_{h}"]; e95, s5 = np.percentile(E, 95), np.percentile(S, 5)
        rows.append({"set": lab, "n": len(cols), "horizon": h, "rho_obs": r, "percentile_in_E": float((E < r).mean() * 100),
                     "percentile_in_S": float((S < r).mean() * 100), "E_95th": e95, "S_5th": s5, "outcome": outcome(r, e95, s5)})
out = pd.DataFrame(rows); out.to_csv(HERE / "p16_step2.tsv", sep="\t", index=False)
print(out.round(3).to_string())
