#!/usr/bin/env python
"""Revision R1, K13. (1) Evidence table: record the three source readings that so far lived only in the K10 checker's
report (Vink HOMA-IR, Campbell HOMA-IR by arm, DIRECT-PLUS pooled BMI and diabetes share) as corrected_value on the
existing rows (run once; refuses if already applied). (2) Additional file draft 4 = manuscript draft 3 with the
approved atlas IDs (D43); TSV and .xlsx, read back."""
import shutil, numpy as np, pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parents[1]; L = R1 / "03_ledger"; OUT = R1 / "01_tables_out" / "2026-12-10_K13_reply-to-C19"
E = L / "COHORT_TABLE_evidence_long.tsv"; e = pd.read_csv(E, sep="\t", dtype=str, keep_default_na=False); n0 = e.shape
n = np.array([72, 78, 9, 9]); m = np.array([31.1, 31.1, 33.5, 30.3]); s = np.array([3.8, 3.8, 4.5, 3.8]); N = n.sum(); M = (n * m).sum() / N
SD = np.sqrt((((n - 1) * s ** 2).sum() + (n * (m - M) ** 2).sum()) / (N - 1)); dia = round(0.083 * 72) + round(0.141 * 78) + round(0.222 * 9)
assert N == 168 and f"{M:.1f} ({SD:.1f})" == "31.2 (3.8)" and dia == 19
UP = [("gse77962_adipose_diet_table", "baseline_glycaemia", "No type 2 diabetes (exclusion criterion). HOMA-IR 4.1 and 3.4 (LCD, VLCD), each +/- 0.3, mean +/- s.e.m.; source cohort of 53 (27 and 26), not the 48 analysed",
       "Vink 2017 Table 1 and Methods, read from the PDF text in 04_analysis/c13_pdftext/vink2017.txt (lines 87-89, 369-371, 377) on 2026-12-10; first read by the K10 Table 1 checker"),
      ("gse43471_adipose_table", "baseline_glycaemia", "Diabetes excluded. HOMA-IR by analysed arm: diet 2.3 (1.3), diet + exercise 2.6 (1.3); 2.9 (1.5) is all 45 including the control and exercise-only arms, which are not analysed",
       "Campbell 2013 Table 1 (PMC3738189), read by the K10 Table 1 checker (04_analysis/verify_k10_table1/FINDINGS.md); not re-read by the code side"),
      ("directplus", "baseline_bmi", f"Pooled by us over the MED and green-MED strata (men 72 and 78, women 9 and 9; 168 participants, 167 analysed): {M:.1f} ({SD:.1f}) kg/m2",
       "arithmetic in k13_evidence_and_file.py from the strata quoted in this row; stratum sizes read by the K10 Table 1 checker from Yaskolka Meir 2023 Table 1"),
      ("directplus", "baseline_glycaemia", f"Pooled by us over the MED and green-MED strata: diabetes in {dia} of 168 ({100 * dia / 168:.0f}%)",
       "arithmetic in k13_evidence_and_file.py from the percentages quoted in this row and the stratum sizes (72, 78, 9, 9)")]
for p, f, cv, how in UP:
    i = e.index[(e.panel == p) & (e.field == f)]; assert len(i) == 1, (p, f, len(i)); i = i[0]
    assert e.at[i, "corrected_value"] == "", "already applied"; e.at[i, "corrected_value"] = cv; e.at[i, "how_checked"] = (e.at[i, "how_checked"] + " | " + how).strip(" |")
    if e.at[i, "verdict"] == "not checked": e.at[i, "verdict"] = "confirmed"; e.at[i, "where"] = "Vink 2017 Table 1; Methods"; e.at[i, "evidence_quote"] = "HOMA-IR 4.1 ± 0.3 | 3.4 ± 0.3 ... Values are mean ± s.e.m."
shutil.copy2(E, E.with_suffix(".tsv.bak_before_K13")); assert e.shape == n0; e.to_csv(E, sep="\t", index=False, lineterminator="\n")
# ---- Additional file draft 4
a = pd.read_csv(R1 / "02_drafts_in/2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_draft3.tsv", sep="\t", dtype=str, keep_default_na=False); assert a.shape == (44, 23)
ids = pd.read_csv(R1 / "01_tables_out/2026-12-10_K12_reply-to-C18/ATLAS_ID_proposal.tsv", sep="\t", dtype=str); mp = dict(zip(ids.current_atlas_id, ids.proposed_atlas_id)); assert len(mp) == 41
old = a["Atlas ID"].copy(); assert set(old) - set(mp) == {"not in the atlas"} and (old != "not in the atlas").sum() == 41
a["Atlas ID"] = [mp.get(x, x) for x in old]; assert a["Atlas ID"][a["Atlas ID"] != "not in the atlas"].is_unique
a.to_csv(OUT / "ADDITIONAL_FILE_all_panels_draft4.tsv", sep="\t", index=False)
pd.DataFrame({"Panel": a.Panel, "Atlas ID (legacy, in the registry until the atlas build)": old, "Atlas ID (approved)": a["Atlas ID"]}).to_csv(OUT / "ATLAS_ID_map.tsv", sep="\t", index=False)
wb = Workbook(); ws = wb.active; ws.title = "All panels"; ws.append(list(a.columns))
for r in a.itertuples(index=False): ws.append(list(r))
for j, c in enumerate(a.columns, 1):
    ws.cell(1, j).font = Font(name="Arial", size=9, bold=True); ws.column_dimensions[get_column_letter(j)].width = min(48, max(12, int(a[c].str.len().quantile(0.75)) + 2))
for row in ws.iter_rows(min_row=1):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        if cell.row > 1: cell.font = Font(name="Arial", size=9)
ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: all panels (draft 4)"
x = OUT / "ADDITIONAL_FILE_all_panels_draft4.xlsx"; wb.save(x)
back = pd.read_excel(x, dtype=str, keep_default_na=False); assert back.shape == (44, 23) and (back.values == a.values).all()
d3 = pd.read_csv(R1 / "02_drafts_in/2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_draft3.tsv", sep="\t", dtype=str, keep_default_na=False)
assert (d3.drop(columns="Atlas ID").values == a.drop(columns="Atlas ID").values).all()  # nothing but the ID column differs
print("evidence rows updated:", len(UP), "| draft 4: 41 IDs replaced, xlsx read back equal, all other cells identical to draft 3")
