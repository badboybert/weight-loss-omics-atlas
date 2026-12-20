#!/usr/bin/env python3
"""Revision R1, P13b (descriptive look-up of the P13 core genes in other layers; no new model) and the plasma
part of P8 (Yousri, 2 and 12 years, with the P8' sign rule).
Proteins: the gene's protein in each plasma/serum panel, kept apart by design (D14):
  within-person  By-Band-Sleeve (Olink, published beta and FDR); Yousri 2 y and 12 y (standardized effect
                 t / sqrt(N) with the sign of the source's paired t, from Table S1; BH over the 1,297 proteins)
  between-arm    DiRECT, STEP 1 (published beta and FDR)
A gene with several assays in a panel is left out (K18). Symbols are matched exactly; assays
annotated to several genes are split on | ; , and matched to each.
CpGs: adipose methylation after bypass (benton_sat, n = 15, SECONDARY panel, v12 effect table, pairs not
re-screened; D25): CpGs annotated to the gene in the v12 CpG-to-gene map.
For each panel: how many core genes are measured, how many are FDR < 0.05, how many of those move in the
direction of the adipose transcript, and the same shares for the non-core genes of the four-cohort universe
(the comparison a reader needs to judge the core's shares).
Output: p13b_lookup_genes.tsv, p13b_summary.tsv, p8_yousri.json
"""
import json, re
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, load_diff, bh

DATA = HERE.parents[2] / "data"
core = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t").set_index("gene")["direction"]
U4 = sorted(set.intersection(*[set(load_diff(p, "baseline_to_end").index) for p in
                               ("gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose")]))
assert set(core.index) <= set(U4)
d141 = pd.read_csv(HERE / "effects" / "gse141221_adipose__baseline_to_end.tsv", sep="\t").set_index("gene")["mean_change"]


def per_gene(df):
    """df: gene, effect, p, q (one row per assay) -> one row per gene symbol measured by a single assay"""
    df = df.dropna(subset=["gene", "effect", "p"]).copy()
    df["gene"] = df["gene"].astype(str).str.split(r"[|;, ]+")
    df = df.explode("gene"); df = df[df.gene.str.match(r"^[A-Z][A-Z0-9-]*$")]
    return df.drop_duplicates("gene", keep=False).set_index("gene")  # K18: a gene with more than one assay in a panel is left out


def published(f):
    t = pd.read_csv(DATA / "proteome" / f, sep="\t")
    t["rev_q"] = bh(t["rev_p"].fillna(1).to_numpy(float))  # BH from p in every panel (STEP's published q is not BH; checker c11)
    return per_gene(t.rename(columns={"rev_beta": "effect", "rev_p": "p", "rev_q": "q"})[["gene", "effect", "p", "q"]])


x = pd.read_excel(DATA / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None)
x = x.iloc[3:, :18]; x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]
assert (x[0].astype(str) == x[8].astype(str)).all() and len(x) == 1297, len(x)
ann = pd.read_excel(DATA / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Annotation", header=1).set_index("Protein")["EntrezGeneSymbol"]
y = pd.DataFrame({"protein": x[0].astype(str).values, "gene": ann.reindex(x[0].astype(str)).values})
for lab, c in (("12y", 9), ("2y", 12), ("late", 15)):
    n, t, p = (pd.to_numeric(x[c + k]).to_numpy(float) for k in range(3))
    y[f"n_{lab}"], y[f"d_{lab}"], y[f"p_{lab}"], y[f"q_{lab}"] = n, t / np.sqrt(n), p, bh(p)
PAN = {"bbs_olink (within-person, bypass/band/sleeve, ~3 y)": published("reversal_olink_bbs.tsv"),
       "yousri_2y (within-person, bypass)": per_gene(y.rename(columns={"d_2y": "effect", "p_2y": "p", "q_2y": "q"})[["gene", "effect", "p", "q"]]),
       "yousri_12y (within-person, bypass)": per_gene(y.rename(columns={"d_12y": "effect", "p_12y": "p", "q_12y": "q"})[["gene", "effect", "p", "q"]]),
       "direct (between-arm, diet, 1 y)": published("reversal_somascan_direct.tsv"),
       "step1 (between-arm, semaglutide, 68 wk)": published("step_semaglutide_proteome_reversal.tsv")}
rows, look = [], pd.DataFrame({"direction": core})
for lab, t in PAN.items():
    t = t[t.index.isin(U4)]; sig = t.q < 0.05
    cdir = core.reindex(t.index); isc = cdir.notna()
    same = np.sign(t.effect) == np.where(cdir == "up", 1, -1)
    # non-core reference for direction: sign of the largest cohort's transcript change
    same_bg = np.sign(t.effect) == np.sign(d141.reindex(t.index))
    k = lab.split(" ")[0]
    look[f"{k}_effect"], look[f"{k}_q"] = t.effect.reindex(look.index), t.q.reindex(look.index)
    rows.append({"panel": lab, "layer": "protein", "genes_measured_in_universe": len(t), "core_measured": int(isc.sum()),
                 "core_fdr05": int((isc & sig).sum()), "core_fdr05_same_direction_as_transcript": int((isc & sig & same).sum()),
                 "noncore_measured": int((~isc).sum()), "noncore_fdr05": int((~isc & sig).sum()),
                 "noncore_fdr05_same_direction_as_transcript": int((~isc & sig & same_bg).sum()),
                 "fisher_p_core_vs_noncore_fdr05": float(stats.fisher_exact([[int((isc & sig).sum()), int((isc & ~sig).sum())],
                                                                             [int((~isc & sig).sum()), int((~isc & ~sig).sum())]])[1])})
# CpGs
b = pd.read_csv(DATA / "methylation" / "benton_sat_reversal.tsv", sep="\t", usecols=["cpg", "delta_beta", "q"])
gm = pd.read_csv(DATA / "methylation" / "cpg_gene_map.tsv", sep="\t").dropna()
gm["genes"] = gm["genes"].str.split(";"); gm = gm.explode("genes").drop_duplicates()
b = b.merge(gm, on="cpg"); b = b[b.genes.isin(U4)]
b["core"] = b.genes.isin(core.index); b["sig"] = b.q < 0.05
gsum = b.groupby("genes").agg(cpgs=("cpg", "size"), cpgs_fdr05=("sig", "sum"), core=("core", "first"))
look["benton_cpgs"], look["benton_cpgs_fdr05"] = gsum.cpgs.reindex(look.index), gsum.cpgs_fdr05.reindex(look.index)
c_, n_ = b[b.core], b[~b.core]
rows.append({"panel": "benton_sat (adipose CpGs after bypass, n = 15, secondary)", "layer": "CpG",
             "genes_measured_in_universe": int(len(gsum)), "core_measured": int(gsum.core.sum()),
             "core_fdr05": int((gsum.core & (gsum.cpgs_fdr05 > 0)).sum()), "noncore_measured": int((~gsum.core).sum()),
             "noncore_fdr05": int((~gsum.core & (gsum.cpgs_fdr05 > 0)).sum()),
             "cpgs_core": len(c_), "cpgs_core_fdr05": int(c_.sig.sum()), "cpgs_noncore": len(n_), "cpgs_noncore_fdr05": int(n_.sig.sum()),
             # genes as units, not CpG rows (checker c11)
             "fisher_p_core_vs_noncore_fdr05": float(stats.fisher_exact(pd.crosstab(gsum.core, gsum.cpgs_fdr05 > 0).to_numpy())[1])})
pd.DataFrame(rows).to_csv(HERE / "p13b_summary.tsv", sep="\t", index=False)
look.reset_index().to_csv(HERE / "p13b_lookup_genes.tsv", sep="\t", index=False)

# P8 plasma (Yousri): 2 y vs 12 y, same 204 people, published summary statistics only
s2, s12 = y.q_2y < 0.05, y.q_12y < 0.05
same = np.sign(y.d_2y) == np.sign(y.d_12y)
undo = (np.sign(y.d_late) != np.sign(y.d_2y)) & (y.q_late < 0.05)
further = (np.sign(y.d_late) == np.sign(y.d_2y)) & (y.q_late < 0.05)
bon = 0.05 / len(y)
res = {"proteins": len(y), "n_per_protein": [int(y.n_2y.min()), int(y.n_2y.max())], "fdr05_2y": int(s2.sum()), "fdr05_12y": int(s12.sum()),
       "bonferroni_2y": int((y.p_2y < bon).sum()), "bonferroni_12y": int((y.p_12y < bon).sum()),
       "spearman_2y_vs_12y_all": float(stats.spearmanr(y.d_2y, y.d_12y)[0]),
       "of_fdr05_2y": {"same_sign_at_12y": int((s2 & same).sum()), "same_sign_and_fdr05_at_12y": int((s2 & same & s12).sum()),
                       "late_change_opposes_fdr05": int((s2 & undo).sum()), "late_change_continues_fdr05": int((s2 & further).sum()),
                       "opposite_sign_and_fdr05_at_12y": int((s2 & ~same & s12).sum())},
       "retained_12y_standardized": float((np.sign(y.d_2y[s2]) * y.d_12y[s2]).sum() / np.abs(y.d_2y[s2]).sum()),
       "note": "2 y and 12 y share each person's baseline sample and no individual data are public, so the correlation and "
               "the retained share carry shared-baseline noise that cannot be removed by splitting; they are upper-leaning."}
json.dump(res, open(HERE / "p8_yousri.json", "w"), indent=1)
pd.set_option("display.width", 250)
print(pd.DataFrame(rows).T.to_string()); print(json.dumps(res, indent=1))
