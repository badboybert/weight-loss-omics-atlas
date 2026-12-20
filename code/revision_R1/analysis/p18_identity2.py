#!/usr/bin/env python3
"""P18 identity screen with all four arrays of a participant (written to disk after the R check noted that
p18_identity2.tsv had been made by an inline run; same code). Genes centred within visit x state, the two states
averaged per participant and visit; partner rank among all 72 after-profiles with (a) the 2,000 highest-variance
genes and (b) the fixed genotype-dependent list of identity_check.py. No test statistic is computed here."""
import re, numpy as np, pandas as pd
from build_panels import read_series_matrix, to_genes, RAW, HERE
ID = eval(re.search(r"^ID = (\[.*?\])", open(HERE / "identity_check.py").read(), re.S | re.M).group(1))
expr, sm = read_series_matrix(RAW / "GSE197285" / "GSE197285_series_matrix.txt.gz")
sm["visit"] = sm["moment of adipose tissue sampling"].str[:2]; sm["state"] = sm["time of adipose tissue sampling"].str[:1]; sm["participant"] = sm["subject_id"]
p2s = {}; intab = False
for line in open(RAW / "GPL17692_full.txt", encoding="utf-8", errors="replace"):
    if line.startswith("!platform_table_end"): break
    if line.startswith("ID\t"): intab = True; continue
    if intab:
        p = line.split("\t"); s = {x.split(" // ")[1].strip() for x in p[7].split(" /// ") if x.count(" // ") >= 1}; s.discard("---")
        if len(s) == 1: p2s[p[0]] = s.pop()
g = to_genes(expr, p2s, sm[(sm.visit == "0 ") & (sm.state == "0")]["sample"]); X = g.copy()
for k, idx in sm.groupby(["visit", "state"]).groups.items():
    c = sm.loc[idx, "sample"]; X[c] = X[c].sub(X[c].mean(axis=1), axis=0)
sexg = ["XIST", "TSIX", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y", "TTTY15", "TTTY14", "PRKY", "TMSB4Y"]
X = X.drop(index=[x for x in sexg if x in X.index])
P = pd.DataFrame({(pid, v): X[s["sample"]].mean(axis=1) for (pid, v), s in sm.groupby(["participant", "visit"])})
pids = sorted(sm.participant.unique()); vs = sorted(sm.visit.unique()); res = {}
for lab, genes in {"top2000": P.var(axis=1).sort_values(ascending=False).index[:2000], "fixed": [i for i in ID if i in P.index]}.items():
    A = P.loc[genes, [(p, vs[0]) for p in pids]].to_numpy(float); B = P.loc[genes, [(p, vs[1]) for p in pids]].to_numpy(float)
    if lab == "fixed":
        A = (A - A.mean(1, keepdims=True)) / A.std(1, keepdims=True); B = (B - B.mean(1, keepdims=True)) / B.std(1, keepdims=True)
    R = np.corrcoef(A.T, B.T)[:len(pids), len(pids):]; res[lab] = (np.diag(R), (R > np.diag(R)[:, None]).sum(1) + 1)
out = pd.DataFrame({"participant": pids, "r_top2000": res["top2000"][0], "rank_top2000": res["top2000"][1], "r_fixed": res["fixed"][0], "rank_fixed": res["fixed"][1]})
old = pd.read_csv(HERE / "p18_identity2.tsv", sep="\t")
assert (old.rank_top2000.values == out.rank_top2000.values).all() and (old.rank_fixed.values == out.rank_fixed.values).all(), "differs from the table used"
out.to_csv(HERE / "p18_identity2.tsv", sep="\t", index=False); print("reproduced; fail both:", list(out[(out.rank_top2000 > 1) & (out.rank_fixed > 1)].participant))
