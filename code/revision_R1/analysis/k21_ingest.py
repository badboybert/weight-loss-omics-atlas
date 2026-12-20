#!/usr/bin/env python3
"""Revision R1, K21 (D61): enter the template files of 06_atlas/incoming/ into the atlas, as the build would for an
outside submission. For each cohort: the build checks of ADD_A_COHORT.md (required columns, finite values, n present,
unique features), BH false discovery rate, 04_analysis/atlas/<id>__baseline_to_post.parquet, one row of
03_ledger/REGISTRY_added.tsv and one row of the all-panel table (draft 15 = manuscript draft 14 + these rows)."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from replib import bh
HERE = Path(__file__).resolve().parent; R1 = HERE.parent; INC = R1 / "06_atlas" / "incoming"
OUT = R1 / "01_tables_out" / "2026-12-11_K21_reply-to-C29-C33"; OUT.mkdir(exist_ok=True)
ORDER = ["poitou_adipose_rna", "pileggi_muscle_rna", "kovac_muscle_rna", "kovac_muscle_meth", "wang_muscle_rna", "vion_muscle_rna"]
assert sorted(p.name for p in INC.iterdir()) == sorted(ORDER)
# what the template does not ask for and the all-panel table needs (see the friction list in K21)
EXTRA = {"poitou_adipose_rna": dict(family="Bariatric surgery", country="France; NR", phase="early after surgery", gly="NR", shares="none reported", tissue="subcutaneous adipose"),
         "pileggi_muscle_rna": dict(family="Bariatric surgery", country="Canada; NR", phase="about 1 year after surgery (between early and long)", gly="NR", shares="none reported", tissue="skeletal muscle"),
         "kovac_muscle_rna": dict(family="Bariatric surgery", country="Germany; NR", phase="about 1 year after surgery (between early and long)", gly="type 2 diabetes in 13 of 26 (by design)", shares="same people as the methylome row (GSE272137)", tissue="skeletal muscle"),
         "kovac_muscle_meth": dict(family="Bariatric surgery", country="Germany; NR", phase="about 1 year after surgery (between early and long)", gly="type 2 diabetes in 13 of 26 (by design)", shares="same people as the transcriptome row (GSE272133)", tissue="skeletal muscle"),
         "wang_muscle_rna": dict(family="Diet or lifestyle", country="Singapore; Asian, as reported", phase="NR", gly="NR", shares="none reported", tissue="skeletal muscle"),
         "vion_muscle_rna": dict(family="Diet or lifestyle", country="France; NR", phase="NR", gly="NR", shares="none reported", tissue="skeletal muscle")}
UNIT = {"transcriptome": "log2 expression change", "methylome": "change in beta value"}
af = pd.read_csv(R1 / "02_drafts_in/2026-12-11_C33_approvals-applied/ADDITIONAL_FILE_all_panels_draft14.tsv", sep="\t", dtype=str, keep_default_na=False); assert af.shape == (45, 25)
reg, rows = [], []
for aid in ORDER:
    t = pd.read_csv(INC / aid / "cohort_table.tsv", sep="\t"); d = pd.read_csv(INC / aid / "cohort_description.tsv", sep="\t", dtype=str, keep_default_na=False).iloc[0]
    rep = json.load(open(HERE / f"k21_build_{aid}.json")); x = EXTRA[aid]
    assert {"feature", "effect", "n", "p"} <= set(t.columns) and t.feature.is_unique and t.feature.notna().all(), aid
    assert np.isfinite(t[["effect", "se", "p", "d"]].to_numpy(float)).all() and (t.n > 0).all() and t.p.between(0, 1).all(), aid
    assert t.n.nunique() == 1 and int(t.n.iloc[0]) == int(d.n_analyzed) == rep["pairs_used"], aid
    t["q"] = bh(t.p.to_numpy(float)); t = t[["feature", "effect", "se", "n", "p", "q", "d"]]
    f = f"{aid}__baseline_to_post.parquet"; t.to_parquet(HERE / "atlas" / f, index=False)
    IDENT = {"poitou_adipose_rna": "yes; all 22 pairs match (independent screen)", "pileggi_muscle_rna": "yes; all 35 pairs match (independent screen)", "kovac_muscle_rna": "yes; all 26 pairs match (independent screen)",
             "kovac_muscle_meth": "not possible for this layer; pairs from sample titles, same participants as the transcriptome row", "wang_muscle_rna": "yes; 4 of 54 pairs excluded (samples exchanged between two pairs of participants)",
             "vion_muscle_rna": "not established (screen inconclusive on this two-colour array); pairs from sample titles"}
    ident = IDENT[aid]; nleft = len(rep["pairs_left_out"])
    reg.append(dict(panel=f"{aid} ({d.accession})", layer="methylation" if d.layer == "methylome" else d.layer, tissue=x["tissue"], intervention=d.intervention, set="atlas only (added after the dated search)",
                    identity_screened=aid not in ("kovac_muscle_meth", "vion_muscle_rna"), b_scope="source study", comparison="baseline to " + d.time_to_post, source="rebuilt", effect_unit=UNIT[d.layer], n=int(d.n_analyzed), features=len(t),
                    changed_fdr05=int((t.q < 0.05).sum()), atlas_file=f))
    rows.append({"Panel": d["name"], "Analysis set": "atlas only (added after the dated search)", "Reason for set": "Identified by the dated search of 11 December 2026 and added through the add-a-cohort template; in no analysis of the paper",
                 "Tissue": x["tissue"], "Omic layer": d.layer, "Platform": d.platform, "Source": d.citation, "Accession": d.accession, "Design": d.design, "Intervention family": x["family"], "Intervention as analyzed": d.intervention,
                 "n analyzed": d.n_analyzed, "Women, %": d.women_pct if ("(" in d.women_pct or d.women_pct == "NR") else f"{d.women_pct} (in the deposit)", "Age, years": d.age_years, "BMI, kg/m2": d.bmi, "Glycemic status at baseline": x["gly"],
                 "Post-intervention sample": d.time_to_post, "Weight change at post sample": d.weight_change_at_post, "Sampling phase": x["phase"], "Medication": d.medication,
                 "Attrition": f"{rep['samples']} samples deposited; {rep['pairs_used']} pairs analyzed, {nleft if nleft else 'none'} left out", "Shares participants with": x["shares"], "Identity check": ident, "Country; race or ethnicity": x["country"], "Atlas ID": aid})
reg = pd.DataFrame(reg); reg.to_csv(R1 / "03_ledger" / "REGISTRY_added.tsv", sep="\t", index=False, lineterminator="\n")
new = pd.concat([af, pd.DataFrame(rows)[af.columns]], ignore_index=True); assert new.shape == (51, 25) and not set(ORDER) & set(af["Atlas ID"]) and new.iloc[:45].equals(af)
new.to_csv(OUT / "ADDITIONAL_FILE_all_panels_draft15.tsv", sep="\t", index=False, lineterminator="\n")
import openpyxl
with pd.ExcelWriter(OUT / "ADDITIONAL_FILE_all_panels_draft15.xlsx", engine="openpyxl") as w:
    new.to_excel(w, index=False, sheet_name="All panels"); w.book.properties.creator = "Bertrand Chin-Ming Tan"; w.book.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"
back = pd.read_excel(OUT / "ADDITIONAL_FILE_all_panels_draft15.xlsx", dtype=str, keep_default_na=False); assert back.equals(new), "xlsx differs from tsv"
print(reg[["panel", "layer", "n", "features", "changed_fdr05"]].to_string(index=False))
