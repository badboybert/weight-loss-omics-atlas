#!/usr/bin/env python3
"""Revision R1, D24 / rule f: CENTRAL without the people who are also in the ANALYSED DIRECT-PLUS arms.
The 40 shared people come from pass4_T2_matches.json; those whose DIRECT-PLUS individual is in the current
DIRECT-PLUS pair list (MED or green-MED, individual 282 out) are removed from CENTRAL. The 16 whose DIRECT-PLUS
record is in the excluded control arm stay (they are counted once).
Reads panels_meth/central.delta.npy (columns in the order of central.pairs.tsv); same CpG filter (>= 90 % of the
remaining pairs) and statistics as build_meth_panels.py.
Output: panels_meth/central_rule_f.pairs.tsv, effects_meth/central_rule_f.tsv, central_rule_f.json
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh

P = HERE / "panels_meth"
pr = pd.read_csv(P / "central.pairs.tsv", sep="\t", dtype=str)
dp = set(pd.read_csv(P / "directplus.pairs.tsv", sep="\t", dtype=str)["participant"])
m = json.load(open(HERE.parent / "03_ledger" / "cohort_table_work" / "pass4_T2_matches.json"))
assert len(m) == 40 and len({x["central_individual"] for x in m}) == 40
out = {x["central_individual"] for x in m if x["directplus_individual"] in dp}
arms = pd.Series([x["directplus_arm"] for x in m if x["directplus_individual"] in dp]).value_counts().to_dict()
assert out <= set(pr.participant)
keep = ~pr.participant.isin(out).to_numpy()
D = np.load(P / "central.delta.npy"); ids = pd.read_csv(P / "central.cpgs.txt", header=None)[0].to_numpy()
assert D.shape == (len(ids), len(pr))
D = D[:, keep]; n = int(keep.sum())
cnt = (~np.isnan(D)).sum(axis=1); ok = cnt >= 0.9 * n
D, ids, cnt = D[ok], ids[ok], cnt[ok]
mu = np.nanmean(D, axis=1, dtype=np.float64); sd = np.nanstd(D, axis=1, ddof=1, dtype=np.float64)
with np.errstate(divide="ignore", invalid="ignore"):
    t = np.where(sd > 0, mu / (sd / np.sqrt(cnt)), 0.0)
p = 2 * stats.t.sf(np.abs(t), cnt - 1); q = bh(p)
pr[keep].to_csv(P / "central_rule_f.pairs.tsv", sep="\t", index=False)
pd.DataFrame({"cpg": ids, "mean_change": mu, "sd_change": sd, "n": cnt, "t": t, "p": p, "q": q}).to_csv(HERE / "effects_meth" / "central_rule_f.tsv", sep="\t", index=False)
old = pd.read_csv(HERE / "effects_meth" / "central.tsv", sep="\t", usecols=["cpg", "mean_change", "sd_change", "n", "q"]).set_index("cpg").loc[ids]
with np.errstate(divide="ignore", invalid="ignore"):
    d_old, d_new = (old.mean_change / old.sd_change).to_numpy(), mu / sd
okk = np.isfinite(d_old) & np.isfinite(d_new)
res = {"central_all": len(pr), "removed_also_in_analysed_directplus": len(out), "removed_by_directplus_arm": arms,
       "central_rule_f": n, "cpgs": int(len(ids)), "fdr05_all120": int((old.q < 0.05).sum()), "fdr05_rule_f": int((q < 0.05).sum()),
       "spearman_standardized_change_120_vs_rule_f": float(stats.spearmanr(d_old[okk], d_new[okk])[0])}
json.dump(res, open(HERE / "central_rule_f.json", "w"), indent=1); print(json.dumps(res, indent=1))
