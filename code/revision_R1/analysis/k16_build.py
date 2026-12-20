#!/usr/bin/env python
"""Revision R1, K16. (1) evidence table: analysed-set sex and age for Lefebvre (53 pairs) and DIRECT-PLUS (167), from
the K10 checker's R output over the built panels (verify_k10_table1/k10_table1_b_cells.out), re-derived here for
Lefebvre from the panel sample sheet. (2) source publications per panel set, derived from the evidence table.
(3) Additional file draft 7 = manuscript draft 6 + two columns + listed cell edits; TSV and .xlsx, read back.
Run once (refuses if the evidence rows are already corrected)."""
import re, json, shutil, pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parents[1]; L = R1 / "03_ledger"; HERE = R1 / "04_analysis"
OUT = R1 / "01_tables_out" / "2026-12-11_K16_reply-to-C22-C23"; C23 = R1 / "02_drafts_in" / "2026-12-11_C23_reader-round-3"
E = L / "COHORT_TABLE_evidence_long.tsv"; e = pd.read_csv(E, sep="\t", dtype=str, keep_default_na=False); shape0 = e.shape
# ---- (1) Lefebvre, the 53 analysed pairs
s = pd.read_csv(HERE / "panels" / "gse83452_liver.samples.tsv", sep="\t"); b = s[s.visit == "baseline"]; f = s[s.visit != "baseline"]
pairs = sorted(set(b.participant) & set(f.participant)); bb = b.set_index("participant").loc[pairs]
import ast
nb = pd.read_csv(HERE / "panels_built.tsv", sep="\t"); n53 = int(nb[(nb.panel == "gse83452_liver") & (nb.contrast == "baseline_to_end")].n_pairs.iloc[0]); assert n53 == 53
facts = {}
if len(pairs) == 53 and bb.index.is_unique:
    nf = int((bb.sex.str.lower().str[0] == "f").sum()); facts["lefebvre"] = dict(n=53, women=nf, age_mean=round(bb.age.mean(), 2), age_sd=round(bb.age.std(), 2))
    assert (nf, f"{bb.age.mean():.1f} ({bb.age.std():.1f})") == (36, "43.3 (13.8)"), (nf, bb.age.mean(), bb.age.std())
else:
    facts["lefebvre"] = "sample sheet holds more than the 53 pairs (%d); value taken from the K10 checker's R output: 36 of 53 women, age 43.32 (13.84)" % len(pairs)
out = (HERE / "verify_k10_table1" / "k10_table1_b_cells.out").read_text(encoding="utf-8", errors="replace")
assert "women: 36 F of 53 = 67.9%" in out and "age (baseline rows): mean 43.32 SD 13.84 n 53" in out
assert "women: 18 F of 167 = 10.8%" in out and "age: mean 51.27 SD 10.74 n 167" in out
UP = [("liver_table", "sex", "36 female / 17 male among the 53 analysed pairs (diet 19 of 28; surgery 17 of 25)"),
      ("liver_table", "age", "Baseline mean 43.3 y, SD 13.8, range 19-74, for the 53 analysed pairs (diet 47.4 SD 13.0; surgery 38.8 SD 13.6)"),
      ("directplus", "sex", "18 female / 149 male among the 167 analysed (MED 81, green-MED 86); 28 / 228 is all 256 including the control arm"),
      ("directplus", "age", "Mean 51.3 y, SD 10.7, range 31.9-82.0, for the 167 analysed (SDRF, time 0); 51.3 (10.6) is all 256")]
how = "analysed-set value computed in R by the K10 Table 1 checker from the built panel (04_analysis/verify_k10_table1/k10_table1_b_cells.out); strings asserted in k16_build.py"
for p, fld, cv in UP:
    i = e.index[(e.panel == p) & (e.field == fld)]; assert len(i) == 1; i = i[0]; assert e.at[i, "corrected_value"] == "", "already applied"
    e.at[i, "corrected_value"] = cv; e.at[i, "how_checked"] = (e.at[i, "how_checked"] + " | " + how).strip(" |")
shutil.copy2(E, E.with_suffix(".tsv.bak_before_K16")); assert e.shape == shape0; e.to_csv(E, sep="\t", index=False, lineterminator="\n")
# ---- (2) source publications: first PMID named in each panel's publication row
mem = pd.read_csv(L / "MEMBERSHIP_44_panels.tsv", sep="\t", dtype=str, keep_default_na=False); mem["ev"] = mem.panel.str.replace(r" \(.*\)$", "", regex=True)
pub = e[e.field == "publication"].set_index("panel"); first = {p: re.search(r"PMID[: ]*(\d{7,8})", pub.at[p, "corrected_value"] or pub.at[p, "value_extracted"]).group(1) for p in pub.index}
assert set(mem.ev) == set(first) and len(mem) == 44
mem["pmid"] = mem.ev.map(first); atlas = mem[~mem.set.str.startswith("not used")]
facts["publications"] = dict(all_43_panels=int(mem.pmid.nunique()), atlas_40_panels=int(atlas.pmid.nunique()), panels_all=int(mem.ev.nunique()) - 1, panels_atlas=int(atlas.ev.nunique()) - 1,
    shared={k: sorted(v) for k, v in mem.groupby("pmid").ev.apply(list).items() if len(v) > 1})
assert (facts["publications"]["panels_all"], facts["publications"]["panels_atlas"]) == (43, 40)
# ---- (3) Additional file draft 7
a = pd.read_csv(C23 / "ADDITIONAL_FILE_all_panels_draft6.tsv", sep="\t", dtype=str, keep_default_na=False); assert a.shape == (44, 23); a0 = a.copy()
idm = pd.read_csv(R1 / "01_tables_out/2026-12-10_K13_reply-to-C19/ATLAS_ID_map.tsv", sep="\t", dtype=str, keep_default_na=False); idm.columns = ["Panel", "legacy", "approved"]
legacy = dict(zip(idm.approved, idm.legacy)); NOTIN = {"Haas et al.": "gse106737_liver_bariatric_table", "Clarke et al.": "gse117070_muscle_exercise_table", "Narath et al.": "mtbls218"}
ev = [NOTIN[p] if p in NOTIN else re.sub(r" \(.*\)$", "", legacy[i]) for p, i in zip(a.Panel, a["Atlas ID"])]
ev = ["yousri_rygb_12yr" if p.startswith("Yousri et al., 12") else x for p, x in zip(a.Panel, ev)]; assert set(ev) == set(first), set(ev) ^ set(first)
val = lambda p, fld: (lambda r: r.corrected_value.iloc[0] or r.value_extracted.iloc[0])(e[(e.panel == p) & (e.field == fld)])
def country(p):
    v = re.split(r";| \(|, per | per ", val(p, "country_setting"))[0].strip(); return v
def race(p):
    v = val(p, "race_ethnicity").strip(); return "NR" if v.lower().startswith(("not reported", "not stated")) else v
a["Country; race or ethnicity"] = [f"{country(p)}; {race(p)}" for p in ev]
reg = pd.read_csv(L / "REGISTRY.tsv", sep="\t"); FAM = {"liver_table (GSE83452)": "Diet and surgery", "gse43471_adipose_table": "Diet or lifestyle", "gse157585_muscle_table": "Exercise", "gse114763_muscle_detraining": "Exercise"}
def fam(p, i):  # same rule as 05_figures/prep_figs.py (Fig. 1a)
    if p in FAM: return FAM[p]
    i = i.lower()
    if any(k in i for k in ("bypass", "bariatric", "sleeve")): return "Bariatric surgery"
    if any(k in i for k in ("semaglutide", "liraglutide", "metformin", "empagliflozin", "dapagliflozin")): return "Drug"
    if any(k in i for k in ("training", "exercise")): return "Exercise"
    if any(k in i for k in ("diet", "kcal", "energy restriction", "weight loss")): return "Diet or lifestyle"
    raise ValueError(i)
rf = {re.sub(r" \(.*\)$", "", p): fam(p, i) for p, i in zip(reg.panel, reg.intervention)}; rf["yousri_rygb_12yr"] = rf.get("yousri_rygb_12yr", rf["yousri_rygb_2yr"])
rf.update({"gse106737_liver_bariatric_table": "Diet and surgery", "gse117070_muscle_exercise_table": "Exercise", "mtbls218": "Bariatric surgery"})  # not in the registry; from the evidence table's intervention_family
a["Intervention family"] = [rf[p] for p in ev]
f1 = pd.read_csv(R1 / "05_figures/data/fig1a.tsv", sep="\t"); atl = a[~a.Panel.isin(list(NOTIN)) & ~a.Panel.str.startswith("Yousri et al., 12")]; assert len(atl) == 40
assert atl["Intervention family"].value_counts().to_dict() == f1.groupby("family").panels.sum().to_dict()  # equals Fig. 1a
ED = [("DiOGenes", "Identity check", "yes", "yes; 9 of 220 pairs excluded"),
      ("Lefebvre et al.", "Identity check", "yes", "yes; 7 of 60 pairs excluded, one exchanged pair of arrays re-paired"),
      # surgery sampling phase: early = within 6 months of surgery; long = 2 years or more; otherwise the time is given
      ("Lefebvre et al.", "Sampling phase", "NR", "NR for the diet program; 1 year after surgery (between early and long)"),
      ("By-Band-Sleeve, metabolome", "Sampling phase", "long after surgery", "mixed: 12 months after surgery or 36 months after randomization"),
      ("Benton et al.", "Sampling phase", "NR", "mixed: 9 to 31 months after surgery"),
      ("Barberio et al. 2021", "Sampling phase", "NR", "about 1 year after surgery (between early and long)"),
      ("Mueller et al.", "Sampling phase", "NR", "mixed: 0.8 to 6.7 years after surgery"),
      ("Bagheri et al.", "Sampling phase", "NR", "early after surgery (3 months) and 1 year"),
      ("Haas et al.", "Sampling phase", "NR", "NR for the lifestyle intervention; 1 year after surgery (between early and long)"),
      ("Narath et al.", "Sampling phase", "early after surgery; 1 year", "early after surgery (1 to 3 weeks); 1 year (between early and long)")]
for p, c, old, new in ED:
    i = a.index[a.Panel == p]; assert len(i) == 1 and a.at[i[0], c] == old, (p, c, a.at[i[0], c]); a.at[i[0], c] = new
cols = list(a0.columns); k = cols.index("Intervention as analyzed"); order = cols[:k] + ["Intervention family"] + cols[k:-1] + ["Country; race or ethnicity", "Atlas ID"]; a = a[order]; assert a.shape == (44, 25)
a.to_csv(OUT / "ADDITIONAL_FILE_all_panels_draft7.tsv", sep="\t", index=False)
pd.DataFrame(ED, columns=["Panel", "Column", "draft 6", "draft 7"]).to_csv(OUT / "ADDITIONAL_FILE_changes_draft6_to_draft7.tsv", sep="\t", index=False)
wb = Workbook(); ws = wb.active; ws.title = "All panels"; ws.append(list(a.columns))
for r in a.itertuples(index=False): ws.append(list(r))
for j, c in enumerate(a.columns, 1):
    ws.cell(1, j).font = Font(name="Arial", size=9, bold=True); ws.column_dimensions[get_column_letter(j)].width = min(48, max(12, int(a[c].str.len().quantile(0.75)) + 2))
for row in ws.iter_rows(min_row=1):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        if cell.row > 1: cell.font = Font(name="Arial", size=9)
ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: all panels (draft 7)"
x = OUT / "ADDITIONAL_FILE_all_panels_draft7.xlsx"; wb.save(x); back = pd.read_excel(x, dtype=str, keep_default_na=False); assert (back.values == a.values).all()
same = a[cols].values == a0.values; assert (~same).sum() == len(ED)  # nothing but the listed cells differs from draft 6
json.dump(facts, open(HERE / "k16_facts.json", "w"), indent=1); print(json.dumps(facts, indent=1))
print(a[["Panel", "Intervention family", "Country; race or ethnicity"]].to_string())
