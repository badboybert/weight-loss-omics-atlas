#!/usr/bin/env python3
"""Revision R1, P9 (plasma proteome by design, D14) and P15 (direction relative to an independent BMI reference).
Panels, keyed by UniProt (proteins with more than one assay in a panel are left out; K18), z = effect / SE (Yousri: the source's paired t):
  within-person  bbs (By-Band-Sleeve, Olink, ~3 y after surgery), yousri_2y, yousri_12y (bypass, same people),
                 ms (MS bariatric, secondary set)
  between-arm    direct (diet vs control, 1 y), step1 (semaglutide vs placebo, 68 wk)
BH FDR from p inside each panel. Families are never pooled; agreement is reported for every ordered pair of
panels with the family of each named. Published summary statistics: participants cannot be resampled, so no
intervals are given.
P9 outputs: p9_panels.tsv (proteins, changed, up, down), p9_pairs.tsv (shared proteins, Spearman of z; among the
discovery panel's FDR < 0.05 proteins: share with the same sign, and share same sign with p < 0.05).
P15: BMI reference for plasma proteins = Goudswaard 2023 Table S5 (INTERVAL, Mendelian-randomization estimate of
BMI on protein; results/bmi_axis_proteome.tsv, proteins with reference p < 0.05). For adipose genes = METSIM
(GSE70353, 770 men, expression on BMI; metsim_bmi_reference.tsv, BH FDR < 0.05 over the file).
Statistic: among features changed after weight loss (FDR < 0.05) that have a reference, the share moving
OPPOSITE to their association with BMI. Adipose: core genes (diet direction), and all genes changed 2 years
after bypass; the lipogenic exception is listed. Output: p15_direction.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh

ROOT = HERE.parents[2]; PR = ROOT / "data" / "proteome"


def one_per(df):
    df = df.dropna(subset=["UniProt", "z", "p"]).copy(); df["UniProt"] = df["UniProt"].astype(str).str.split(r"[|;, ]+")
    df = df.explode("UniProt"); df = df[df.UniProt.str.match(r"^[A-Z][A-Z0-9]{5,9}$")]
    df = df.drop_duplicates("UniProt", keep=False).set_index("UniProt"); df["q"] = bh(df.p.to_numpy(float)); return df  # K18: a protein with more than one assay in a panel is left out (the published tables are sorted by p, so "first listed" would be smallest p)


def pub(f):
    t = pd.read_csv(PR / f, sep="\t"); t["z"] = t.rev_beta / t.rev_se
    return one_per(t.rename(columns={"rev_p": "p"})[["UniProt", "gene", "z", "p"]])


x = pd.read_excel(PR / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None).iloc[3:, :18]
x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]; assert len(x) == 1297
ann = pd.read_excel(PR / "raw" / "yousri_tables_s003.xlsx", sheet_name="Annotation", header=1).set_index("Protein")
yo = lambda c: one_per(pd.DataFrame({"UniProt": ann["UniProt"].reindex(x[0].astype(str)).values, "gene": ann["EntrezGeneSymbol"].reindex(x[0].astype(str)).values,
                                     "z": pd.to_numeric(x[c + 1]).values, "p": pd.to_numeric(x[c + 2]).values}))
PAN = {"bbs": ("within-person", pub("reversal_olink_bbs.tsv")), "yousri_2y": ("within-person", yo(12)), "yousri_12y": ("within-person", yo(9)),
       "ms": ("within-person (secondary)", pub("bariatric_ms_proteome_reversal.tsv")),
       "direct": ("between-arm", pub("reversal_somascan_direct.tsv")), "step1": ("between-arm", pub("step_semaglutide_proteome_reversal.tsv"))}
pd.DataFrame([{"panel": k, "design": d, "proteins": len(t), "changed_fdr05": int((t.q < 0.05).sum()), "up": int(((t.q < 0.05) & (t.z > 0)).sum()),
               "down": int(((t.q < 0.05) & (t.z < 0)).sum())} for k, (d, t) in PAN.items()]).to_csv(HERE / "p9_panels.tsv", sep="\t", index=False)
rows = []
for a, (da, ta) in PAN.items():
    for b, (db, tb) in PAN.items():
        if a == b:
            continue
        sh = ta.index.intersection(tb.index); A, Bt = ta.loc[sh], tb.loc[sh]; disc = (A.q < 0.05).to_numpy()
        same = (np.sign(A.z) == np.sign(Bt.z)).to_numpy(); pu = float((Bt.z > 0).mean()); pa = float((A.z[disc] > 0).mean()) if disc.any() else np.nan
        rows.append({"discovery": a, "replication": b, "design_discovery": da, "design_replication": db, "same_people": {a, b} == {"yousri_2y", "yousri_12y"},
                     "shared_proteins": len(sh), "rho": float(stats.spearmanr(A.z, Bt.z)[0]), "k_discovery_fdr05": int(disc.sum()),
                     "same_sign": float(same[disc].mean()) if disc.any() else np.nan, "same_sign_p05": float((same & (Bt.p < 0.05).to_numpy())[disc].mean()) if disc.any() else np.nan,
                     "chance_same_sign": pa * pu + (1 - pa) * (1 - pu) if disc.any() else np.nan})
pd.DataFrame(rows).to_csv(HERE / "p9_pairs.tsv", sep="\t", index=False)

# ---- P15
ax = pd.read_csv(ROOT / "signature-pivot" / "results" / "bmi_axis_proteome.tsv", sep="\t").set_index("UniProt"); ax = ax[ax.bmi_p < 0.05]
out = []
for k, (d, t) in PAN.items():
    s = t[(t.q < 0.05) & t.index.isin(ax.index)]; opp = np.sign(s.z) != np.sign(ax.bmi_beta.reindex(s.index))
    out.append({"set": f"plasma proteins changed, {k} ({d})", "reference": "Goudswaard 2023 S5 (INTERVAL, MR of BMI on protein), p < 0.05", "with_reference": len(s),
                "opposite_to_bmi": int(opp.sum()), "share": float(opp.mean()) if len(s) else np.nan, "binomial_p_vs_half": float(stats.binomtest(int(opp.sum()), len(s)).pvalue) if len(s) else np.nan})
g = pd.read_csv(HERE / "metsim_bmi_reference.tsv", sep="\t")[["gene", "bmi_beta", "bmi_p"]].dropna().query("gene != '---'").drop_duplicates("gene").set_index("gene")  # D37: rebuilt reference (build_metsim_reference.py)
g = g[bh(g.bmi_p.to_numpy(float)) < 0.05]
core = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t").set_index("gene")
by = pd.read_csv(HERE / "effects" / "gse199063_adipose__baseline_to_end.tsv", sep="\t").set_index("gene")
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"]; by = by.loc[by.index.intersection(uni)]; by = by[bh(by.p.to_numpy(float)) < 0.05]
fa = [set(l.rstrip("\n").split("\t")[2:]) for l in open(HERE / "gene_sets" / "Reactome_Pathways_2024.gmt", encoding="utf-8") if l.startswith("Fatty Acid Metabolism\t")][0]
REF = "METSIM adipose (GSE70353, 770 men), expression on BMI, FDR < 0.05"
for lab, sgn in (("adipose core genes, direction during the diet", np.where(core.direction == "up", 1, -1)), ):
    s = pd.Series(sgn, index=core.index); s = s[s.index.isin(g.index)]; opp = s != np.sign(g.bmi_beta.reindex(s.index))
    out.append({"set": lab, "reference": REF, "with_reference": len(s), "opposite_to_bmi": int(opp.sum()), "share": float(opp.mean()), "binomial_p_vs_half": float(stats.binomtest(int(opp.sum()), len(s)).pvalue)})
    f = s[s.index.isin(fa)]; of = f != np.sign(g.bmi_beta.reindex(f.index))
    out.append({"set": lab + ", fatty-acid-metabolism genes only", "reference": REF, "with_reference": len(f), "opposite_to_bmi": int(of.sum()), "share": float(of.mean()), "binomial_p_vs_half": float(stats.binomtest(int(of.sum()), len(f)).pvalue)})
s = np.sign(by.mean_change); s = s[s.index.isin(g.index)]; opp = s != np.sign(g.bmi_beta.reindex(s.index))
out.append({"set": "adipose genes changed 2 years after bypass", "reference": REF, "with_reference": len(s), "opposite_to_bmi": int(opp.sum()), "share": float(opp.mean()), "binomial_p_vs_half": float(stats.binomtest(int(opp.sum()), len(s)).pvalue)})
pd.DataFrame(out).to_csv(HERE / "p15_direction.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(pd.read_csv(HERE / "p9_panels.tsv", sep="\t").to_string()); print(pd.DataFrame(rows).drop(columns=["design_discovery", "design_replication"]).round(2).to_string()); print(pd.DataFrame(out).drop(columns="reference").round(3).to_string())
