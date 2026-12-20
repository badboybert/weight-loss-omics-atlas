#!/usr/bin/env python3
"""Revision R1, K29: the all-panel Additional file .xlsx from manuscript draft 21 (cells unchanged), read back equal."""
import pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parents[1]
SRC = R1 / "02_drafts_in" / "2026-12-15_C46_colleague-review-applied" / "ADDITIONAL_FILE_all_panels_draft21.tsv"
OUT = R1 / "01_tables_out" / "2026-12-15_K29_reply-to-C46"
a = pd.read_csv(SRC, sep="\t", dtype=str, keep_default_na=False); assert a.shape == (51, 25), a.shape
wb = Workbook(); ws = wb.active; ws.title = "All panels"; ws.append(list(a.columns))
for r in a.itertuples(index=False): ws.append(list(r))
for j, c in enumerate(a.columns, 1):
    ws.cell(1, j).font = Font(name="Arial", size=9, bold=True); ws.column_dimensions[get_column_letter(j)].width = min(48, max(12, int(a[c].str.len().quantile(0.75)) + 2))
for row in ws.iter_rows(min_row=1):
    for cell in row:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        if cell.row > 1: cell.font = Font(name="Arial", size=9)
ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: all panels (draft 21)"
x = OUT / "ADDITIONAL_FILE_all_panels_draft21.xlsx"; wb.save(x)
back = pd.read_excel(x, dtype=str, keep_default_na=False); assert back.shape == a.shape and (back.values == a.values).all(), "xlsx read-back differs from the TSV"
print("xlsx read back equal to the TSV:", back.shape)
