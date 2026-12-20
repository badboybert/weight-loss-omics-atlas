#!/usr/bin/env python3
"""Schutte et al. (GSE197285) as an atlas table and an all-panel row (C27 item 2). Validation only: found by the dated
search after the core was fixed; in no analysis except the pre-specified P18 test. Writes the atlas parquet, the one-row
registry extension and Additional file draft 11 (manuscript draft 10 plus this row)."""
import numpy as np, pandas as pd
from replib import HERE, load_diff, panel_stats
R1 = HERE.parent; D = load_diff("gse197285_adipose", "baseline_to_end"); D = D[np.isfinite(D).all(axis=1)]; n = D.shape[1]; assert n == 50
d, p, q = panel_stats(D.to_numpy(float)); M = D.to_numpy(float)
t = pd.DataFrame({"feature": D.index.astype(str), "effect": M.mean(axis=1), "se": M.std(axis=1, ddof=1) / np.sqrt(n), "n": n, "p": p, "q": q, "d": d})
assert t.feature.is_unique and np.isfinite(t[["effect", "se", "p", "q", "d"]].to_numpy()).all()
fn = "schutte_adipose__baseline_to_end.parquet"; t.to_parquet(HERE / "atlas" / fn, index=False)
s = pd.read_csv(HERE / "panels" / "gse197285_adipose.samples.tsv", sep="\t"); pr = pd.read_csv(HERE / "effects" / "gse197285_adipose__baseline_to_end.pairs.tsv", sep="\t")
sex = s.drop_duplicates("participant").set_index("participant").sex.loc[pr.participant]; women = int((sex.str.lower() == "female").sum())
SET = "validation (identified by the dated search)"
pd.DataFrame([dict(panel="schutte_adipose (GSE197285)", layer="transcriptome", tissue="subcutaneous adipose", intervention="25% energy restriction, 12 weeks", set=SET, identity_screened=True,
                   b_scope="source trial", comparison="baseline to end of diet", source="rebuilt", effect_unit="log2 expression change", n=n, features=len(t), changed_fdr05=int((q < 0.05).sum()), atlas_file=fn)]
             ).to_csv(R1 / "03_ledger" / "REGISTRY_validation.tsv", sep="\t", index=False, lineterminator="\n")
a = pd.read_csv(R1 / "02_drafts_in/2026-12-11_C25_reader-round-4/ADDITIONAL_FILE_all_panels_draft10.tsv", sep="\t", dtype=str, keep_default_na=False); assert len(a) == 44
row = {c: "NR" for c in a.columns}
row.update({"Panel": "Schutte et al.", "Analysis set": SET, "Reason for set": "Identified by the dated search of 11 December 2026, after the shared core was fixed; used only for the pre-specified test of the core",
            "Tissue": "subcutaneous adipose", "Omic layer": "transcriptome", "Platform": "Affymetrix Human Gene 2.1 ST (GPL17692)", "Source": "Schutte 2022; PMID 35102369", "Accession": "GSE197285",
            "Design": "within-person; randomized three-arm trial, the two diet arms pooled; habitual-diet controls (n = 18) used as comparison",
            "Intervention family": "Diet or lifestyle", "Intervention as analyzed": "25% energy restriction with a high- or low-nutrient-quality diet, 12 weeks", "n analyzed": str(n),
            "Women, %": f"{round(100 * women / n)} (in the deposit)", "Post-intervention sample": "12 weeks", "Weight change at post sample": "−8.4 kg (3.2) and −6.3 kg (3.9) by arm, in the trial's completers (34 and 39)",
            "Age, years": "median 61 and 60 by arm, in the trial's completers", "BMI, kg/m2": "31.8 (3.4) and 31.2 (3.3) by arm, in the trial's completers",
            "Glycemic status at baseline": "diabetes excluded at screening (fasting glucose > 7 mmol/L or 2-hour glucose > 11.1 mmol/L)",
            "Sampling phase": "during active weight loss", "Attrition": f"80 randomized to the two diet arms, 73 completed, 54 with adipose expression data; {n} analyzed (4 left out by the identity rule)",
            "Shares participants with": "none stated; a separate trial (NCT02194504) at the same university as Van Bussel et al.",
            "Identity check": "yes", "Country; race or ethnicity": "Netherlands; NR", "Atlas ID": "schutte_adipose_rna"})
assert set(row) == set(a.columns)
out = pd.concat([a.iloc[:41], pd.DataFrame([row]), a.iloc[41:]], ignore_index=True)  # before the three 'not used' rows
assert (a.iloc[41:]["Analysis set"] == "not used").all() and len(out) == 45
K = R1 / "01_tables_out" / "2026-12-11_K20_reply-to-C27"
out.to_csv(K / "ADDITIONAL_FILE_all_panels_draft11.tsv", sep="\t", index=False, lineterminator="\n")
print(len(t), "genes;", int((q < 0.05).sum()), "at FDR<0.05; women", women, "of", n)
