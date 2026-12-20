#!/usr/bin/env python
"""Revision R1, K12: apply the checked corrections (verify_k12/FINDINGS.md) to the manuscript Additional file draft 1
and write draft 2 as TSV and .xlsx, plus a change list. Every edit asserts the old cell, so a changed draft refuses."""
import re, pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parents[1]; OUT = R1 / "01_tables_out" / "2026-12-10_K12_reply-to-C18"
SRC = R1 / "02_drafts_in" / "2026-12-10_C18_K11-applied-additional-file" / "ADDITIONAL_FILE_all_panels_draft1.tsv"
a = pd.read_csv(SRC, sep="\t", dtype=str, keep_default_na=False); assert a.shape == (44, 23); a = a.set_index("Panel", drop=False)
W, A, B, G, Wt, M, ID, AT = "Women, %", "Age, years", "BMI, kg/m2", "Glycemic status at baseline", "Weight change at post sample", "Medication", "Identity check", "Attrition"
NC, NE = "not confirmed (source not read)", "not extracted (panel not used)"
ED = [  # panel, column, old, new, why
 ("Barberio et al. 2016", "Intervention as analyzed", "8 months of supervised aerobic or resistance training", "8 months of supervised aerobic training, or aerobic combined with resistance training (group per participant NR)", "no resistance-only group in the source"),
 ("Yousri et al., 2 years", M, "NR", "antihypertensives in 38% and 30% (maintainers, regainers) (a); antidiabetic drugs NR", "the source reports it"),
 ("Yousri et al., 12 years", M, "NR", "antihypertensives in 38% and 30% (maintainers, regainers) (a); antidiabetic drugs NR", "the source reports it"),
 ("Plaza-Florido et al.", "Shares participants with", "same trial as GSE193771 (7 of the 10 children in both)", "same trial as GSE193771 (6 of the 10 children are among the 8 analyzed there)", "one shared child was excluded from the other panel"),
 ("Lefebvre et al.", "Shares participants with", "37 of its pairs are also in GSE106737 (not used)", "37 of the 60 deposited pairs are also in GSE106737 (not used)", "37 was counted before the identity exclusions"),
 ("Landen et al.", A, "32.8 (8.6) over 68 pairs (b)", "33.1 (8.6) (b)", "value for the 52 people analyzed (k12.landen.analysed_52)"),
 ("Landen et al.", W, "38", "38 (b)", "counted by us from the deposit"),
 ("Mueller et al.", W, "50 (a)", "50 (b)", "8 of the 16 analyzed (k12.leipzig.analysed_16)"),
 ("Mueller et al.", A, "52.2 [25.9; 63.9], discovery set (a)", "51.6 (9.9) (b)", "value for the 16 analyzed"),
 ("Mueller et al.", B, "54.0 [43.0; 71.7], discovery set (a)", "54.3 (7.7) (b)", "value for the 16 analyzed"),
 ("Mueller et al.", Wt, "BMI -15.2 and -18.2 (discovery and validation sets) (a)", "-53.7 kg (23.0), -31.6% (8.0) (b)", "value for the 16 analyzed"),
 ("Mueller et al.", ID, "yes", "yes; 2 of 18 pairs excluded, one re-ordered in time", "explains 18 to 16"),
 ("Altmae et al.", W, "50 (a)", "63 (b)", "5 of the 8 children analyzed (checker's count from the deposit)"),
 ("Altmae et al.", ID, "yes", "yes; 2 children excluded", "as other rows"),
 ("Ahrens et al.", A, "42.7 (6.4) (b)", "42.7 (6.3) (b)", "SD 6.345"),
 ("Kerr et al.", M, "metformin or diet in the 3 women with diabetes; antihypertensives in 16 at baseline", "metformin or diet in the 3 women with diabetes; antihypertensives in 16 at baseline (a)", "counts are for the source's 50 women"),
 ("Kerr et al.", AT, "arrays: 50 at baseline, 49 at 2 years, 38 at 5 years", "arrays: 50 at baseline, 49 at 2 years, 38 at 5 years; 36 after two near-duplicate arrays were removed", "explains 38 to 36"),
 ("DIRECT-PLUS", AT, "294 randomized; 256 with paired arrays passing quality control (all arms)", "294 randomized; 256 with paired arrays passing quality control (all arms); 167 in these two arms after one identity exclusion", "explains 256 to 167"),
 ("Lindholm et al., expression", W, "45", "45 (b)", "counted by us"), ("Lindholm et al., methylation", W, "59", "59 (b)", "counted by us"), ("Haas et al.", W, "61", "61 (b)", "counted by us"),
 ("Liu et al.", "Sampling phase", "NR", "not applicable", "as the other drug rows without a weight-loss aim"),
 ("Benton et al.", "Post-intervention sample", "mean 17.5 months (9 to 31)", "mean 17.5 months (range 9 to 31)", "the bracket is a range"),
 ("By-Band-Sleeve, proteome", AT, "125 pairs assayed; 118 after the source's quality control", "125 pairs assayed; 118 after the source's exclusions", "five of the seven were not quality-control removals"),
 ("Kulkarni et al. 2020", Wt, "NR", "weight lost in both arms; amount NR", "the source says so"),
 ("Castaner et al.", "Reason for set", "No weight-loss aim or reported weight change; BMI not reported", "No weight-loss aim or reported weight change; BMI not reported; fewer than 20 participants", "rule h also fails (n = 18)"),
] + [("Wewer Albrechtsen et al.", c, "NR", NC, "never looked up; NR would say the source does not report it") for c in (W, A, B, G, Wt, M)] \
  + [("Narath et al.", c, "NR", NE, "never extracted") for c in (B, Wt, M)]
log = []
for p, c, old, new, why in ED:
    assert a.loc[p, c] == old, (p, c, a.loc[p, c]); a.loc[p, c] = new; log.append({"Panel": p, "Column": c, "Draft 1": old, "Draft 2": new, "Why": why})
assert len(log) == 35
minus = lambda s: re.sub(r"(?<![\w\)])-(?=\d)", "−", s)  # a hyphen that starts a number becomes a minus sign; ranges and accessions untouched
NUMC = [c for c in a.columns if c not in ("Panel", "Accession", "Atlas ID", "Source", "Platform")]; nm = 0
for c in NUMC:
    new = a[c].map(minus); nm += int((new != a[c]).sum()); a[c] = new
assert not a["Accession"].str.contains("−").any()
a.to_csv(OUT / "ADDITIONAL_FILE_all_panels_draft2.tsv", sep="\t", index=False); pd.DataFrame(log).to_csv(OUT / "ADDITIONAL_FILE_changes_draft1_to_draft2.tsv", sep="\t", index=False)
wb = Workbook(); ws = wb.active; ws.title = "All panels"; ws.append(list(a.columns))
for r in a.itertuples(index=False): ws.append(list(r))
for j, c in enumerate(a.columns, 1):
    ws.cell(1, j).font = Font(name="Arial", size=9, bold=True); ws.column_dimensions[get_column_letter(j)].width = min(48, max(12, int(a[c].str.len().quantile(0.75)) + 2))
for row in ws.iter_rows(min_row=1):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        if cell.row > 1: cell.font = Font(name="Arial", size=9)
ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: all panels (draft 2)"
x = OUT / "ADDITIONAL_FILE_all_panels_draft2.xlsx"; wb.save(x)
back = pd.read_excel(x, dtype=str, keep_default_na=False); assert back.shape == (44, 23) and (back.values == a.values).all(), "xlsx read-back differs from the TSV"
print(len(log), "cells changed;", nm, "cells with a minus sign set; xlsx read back equal to the TSV")
