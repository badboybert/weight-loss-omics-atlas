#!/usr/bin/env python3
"""Revision R1, rows asked for in C13 (2026-12-10). Deterministic; no resampling. Output: c13_rows.json, c13_metsim_enzymes.tsv
1. METSIM adipose (GSE70353, 770 men): association of expression with BMI for the lipogenic enzymes and LEP
   (data/features/bmi_axis_transcriptome.tsv; BH FDR over the file, as in p9_p15_proteome.py).
2. Liver (GSE83452): per-gene SD of the within-person log2 change by route (median and quartiles over genes),
   and the per-panel coefficient of 'changed in other cohorts' (p6_per_panel.tsv).
3. GSE77962 arms: genes at BH FDR < 0.05 by arm (over the arm's own genes and over the P12 universe), per-gene SD
   of change and median absolute mean change by arm.
4. Plasma counts on the published unit (one row per assay): By-Band-Sleeve and Yousri, BH from p.
"""
import json
import numpy as np, pandas as pd
from replib import HERE, bh

ROOT = HERE.parents[2]
out = {}

g = pd.read_csv(HERE / "metsim_bmi_reference.tsv", sep="\t")[["gene", "bmi_beta", "bmi_p"]].dropna().query("gene != '---'").drop_duplicates("gene").set_index("gene")  # D37: rebuilt reference (build_metsim_reference.py)
g["bmi_q"] = bh(g.bmi_p.to_numpy(float))
enz = g.reindex(["ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP"]).reset_index()
enz["direction_with_higher_bmi"] = np.where(enz.bmi_beta.isna(), "not in file", np.where(enz.bmi_beta > 0, "higher", "lower"))
enz.to_csv(HERE / "c13_metsim_enzymes.tsv", sep="\t", index=False)
out["metsim_genes_in_file"] = int(len(g)); out["metsim_fdr05"] = int((g.bmi_q < 0.05).sum())


def noise(f, uni=None):
    t = pd.read_csv(HERE / "effects" / f, sep="\t").set_index("gene")
    q = bh(t.p.to_numpy(float)); r = {"n": int(t.n.iloc[0]), "genes": len(t), "fdr05": int((q < 0.05).sum()),
                                      "sd_change_median": float(t.sd_change.median()), "sd_change_q1": float(t.sd_change.quantile(.25)), "sd_change_q3": float(t.sd_change.quantile(.75)),
                                      "abs_mean_change_median": float(t.mean_change.abs().median())}
    if uni is not None:
        u = t.loc[t.index.intersection(uni)]; r["genes_universe"] = len(u); r["fdr05_universe"] = int((bh(u.p.to_numpy(float)) < 0.05).sum())
    return r


uni = pd.read_csv(HERE / "p12_universe.txt")["gene"]
out["liver"] = {k: noise(f"gse83452_liver__baseline_to_end_{k}.tsv") for k in ("diet", "surgery")}
out["vink"] = {k: noise(f"gse77962_adipose__baseline_to_end_{k}.tsv", uni) for k in ("LCD", "VLCD")}
p6 = pd.read_csv(HERE / "p6_per_panel.tsv", sep="\t"); p6 = p6[p6.annotation == "changed_in_other_cohorts"].set_index("panel")
out["p6_changed_in_other_cohorts_per_panel"] = {k: [float(r.coef), float(r.lo), float(r.hi), int(r.genes_with_annotation)] for k, r in p6.iterrows()}

b = pd.read_csv(ROOT / "data" / "proteome" / "reversal_olink_bbs.tsv", sep="\t")
out["bbs_assays"] = {"assays": len(b), "fdr05_bh_from_p": int((bh(b.rev_p.fillna(1).to_numpy(float)) < 0.05).sum()),
                     "fdr05_published_q": int((b.rev_q < 0.05).sum()), "unique_uniprot": int(b.UniProt.nunique())}
json.dump(out, open(HERE / "c13_rows.json", "w"), indent=1)
print(enz.to_string()); print(json.dumps(out, indent=1))
