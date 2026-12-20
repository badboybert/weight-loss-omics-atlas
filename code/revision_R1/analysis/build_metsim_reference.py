#!/usr/bin/env python3
"""Revision R1 (C14 request 8): rebuild the METSIM adipose BMI reference from the GEO deposit, with a script.
Input : data/features/raw/GSE70353_series_matrix.txt.gz (log2 expression; BMI per sample in the characteristics),
        data/features/raw/gpl13667_probe2sym.tsv (probe, gene symbol).
Model : per probe, ordinary least squares of log2 expression on BMI over samples with a BMI; two-sided t test.
Gene  : the probe with the highest mean expression per gene symbol (K18, C25: a rule that does not look at the BMI
        association; the rule of the other array panels). Probes without a symbol or with several are left out.
Output: metsim_bmi_reference.tsv (gene, probe, bmi_beta, bmi_p, bmi_q, n) and a comparison with the table used so far
        (data/features/bmi_axis_transcriptome.tsv, which has no builder on disk) in metsim_rebuild_compare.json.
"""
import gzip, io, json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh

RAW = HERE.parents[1] / "data" / "features" / "raw"
L = gzip.open(RAW / "GSE70353_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace").read().split("\n")
ch = [l for l in L if l.startswith("!Sample_characteristics_ch1") and '"bmi: ' in l]; assert len(ch) == 1
bmi = pd.to_numeric(pd.Series([x.strip('"').replace("bmi: ", "") for x in ch[0].split("\t")[1:]]), errors="coerce").to_numpy()
i0, i1 = L.index("!series_matrix_table_begin"), L.index("!series_matrix_table_end")
X = pd.read_csv(io.StringIO("\n".join(L[i0 + 1:i1])), sep="\t", index_col=0); del L
assert X.shape[1] == len(bmi), (X.shape, len(bmi))
ok = ~np.isnan(bmi); Y = X.loc[:, ok].to_numpy(float); b = bmi[ok]; n = int(ok.sum())
keep = ~np.isnan(Y).any(axis=1); Y = Y[keep]; probes = X.index[keep]
bc = b - b.mean(); Yc = Y - Y.mean(axis=1, keepdims=True); sxx = (bc ** 2).sum()
beta = Yc @ bc / sxx; res = Yc - np.outer(beta, bc); se = np.sqrt((res ** 2).sum(axis=1) / (n - 2) / sxx)
p = 2 * stats.t.sf(np.abs(beta / se), n - 2)
t = pd.DataFrame({"probe": probes, "bmi_beta": beta, "bmi_p": p, "mean_expr": Y.mean(axis=1)})
m = pd.read_csv(RAW / "gpl13667_probe2sym.tsv", sep="\t", header=None, names=["probe", "gene"], dtype=str).dropna()
m = m[~m.gene.str.contains("///")]
t = t.merge(m, on="probe").sort_values(["mean_expr", "probe"], ascending=[False, True]).drop_duplicates("gene").sort_values("gene")
t["bmi_q"] = bh(t.bmi_p.to_numpy()); t["n"] = n
t[["gene", "probe", "bmi_beta", "bmi_p", "bmi_q", "n"]].to_csv(HERE / "metsim_bmi_reference.tsv", sep="\t", index=False)
old = pd.read_csv(HERE.parents[1] / "data" / "features" / "bmi_axis_transcriptome.tsv", sep="\t").dropna().drop_duplicates("gene").set_index("gene")
new = t.set_index("gene"); sh = old.index.intersection(new.index)
six = ["ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP"]
out = {"samples_with_bmi": n, "probes_tested": int(len(probes)), "genes_rebuilt": len(new), "genes_old_table": len(old), "shared": len(sh),
       "only_in_old": int(len(old.index.difference(new.index))), "only_in_rebuilt": int(len(new.index.difference(old.index))),
       "max_abs_diff_beta_shared": float((old.bmi_beta[sh] - new.bmi_beta[sh]).abs().max()), "share_identical_beta_1e-9": float(((old.bmi_beta[sh] - new.bmi_beta[sh]).abs() < 1e-9).mean()),
       "same_sign_shared": float((np.sign(old.bmi_beta[sh]) == np.sign(new.bmi_beta[sh])).mean()),
       "fdr05_old": int((bh(old.bmi_p.to_numpy()) < 0.05).sum()), "fdr05_rebuilt": int((new.bmi_q < 0.05).sum()),
       "six": {g: [float(new.bmi_beta[g]), float(new.bmi_q[g]), float(old.bmi_beta[g])] for g in six}}
json.dump(out, open(HERE / "metsim_rebuild_compare.json", "w"), indent=1); print(json.dumps(out, indent=1))

# Does the obesity-direction result (P15, adipose rows) move under the rebuilt table?
g = new[new.bmi_q < 0.05]
core = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t").set_index("gene")
by = pd.read_csv(HERE / "effects" / "gse199063_adipose__baseline_to_end.tsv", sep="\t").set_index("gene")
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"]; by = by.loc[by.index.intersection(uni)]; by = by[bh(by.p.to_numpy(float)) < 0.05]
r = {}
for lab, s in (("core", pd.Series(np.where(core.direction == "up", 1, -1), index=core.index)), ("bypass", np.sign(by.mean_change))):
    s = s[s.index.isin(g.index)]; opp = s != np.sign(g.bmi_beta.reindex(s.index)); r[lab] = [int(opp.sum()), len(s), float(opp.mean())]
out["p15_with_rebuilt_reference"] = r
json.dump(out, open(HERE / "metsim_rebuild_compare.json", "w"), indent=1); print(r)
