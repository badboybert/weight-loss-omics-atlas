#!/usr/bin/env python
"""Revision R1, K17: Additional file draft 9 = manuscript draft 8 with four country cells corrected (verify_k17), and the .xlsx."""
import pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parents[1]; OUT = R1 / "01_tables_out" / "2026-12-11_K17_reply-to-C24"
a = pd.read_csv(R1 / "02_drafts_in/2026-12-11_C24_K16-applied/ADDITIONAL_FILE_all_panels_draft8.tsv", sep="\t", dtype=str, keep_default_na=False); assert a.shape == (44, 25); a0 = a.copy()
C = "Country; race or ethnicity"
ED = [("DiOGenes", "eight European countries; NR", "Europe, multicenter; NR"),
      ("EMPEROR", "multinational, Europe 642 of 1134; White 85%, Asian 8%, Black 2%", "multinational, Europe 642 of 1134; White 84%, Asian 8%, Black 2%"),
      ("Connolly et al.", "Sweden; White European", "Sweden and UK; White European (a)"),
      ("Narath et al.", "Austria; NR", "Austria and Switzerland; NR")]
for p, old, new in ED:
    i = a.index[a.Panel == p]; assert len(i) == 1 and a.at[i[0], C] == old, (p, a.at[i[0], C]); a.at[i[0], C] = new
assert (a.values != a0.values).sum() == len(ED)
a.to_csv(OUT / "ADDITIONAL_FILE_all_panels_draft9.tsv", sep="\t", index=False)
pd.DataFrame([(p, C, o, n) for p, o, n in ED], columns=["Panel", "Column", "draft 8", "draft 9"]).to_csv(OUT / "ADDITIONAL_FILE_changes_draft8_to_draft9.tsv", sep="\t", index=False)
wb = Workbook(); ws = wb.active; ws.title = "All panels"; ws.append(list(a.columns))
for r in a.itertuples(index=False): ws.append(list(r))
for j, c in enumerate(a.columns, 1):
    ws.cell(1, j).font = Font(name="Arial", size=9, bold=True); ws.column_dimensions[get_column_letter(j)].width = min(48, max(12, int(a[c].str.len().quantile(0.75)) + 2))
for row in ws.iter_rows(min_row=1):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        if cell.row > 1: cell.font = Font(name="Arial", size=9)
ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: all panels (draft 9)"
x = OUT / "ADDITIONAL_FILE_all_panels_draft9.xlsx"; wb.save(x); back = pd.read_excel(x, dtype=str, keep_default_na=False); assert (back.values == a.values).all(); print("ok", a.shape)
