#!/usr/bin/env python3
"""Revision R1, K29 (K27 Q16): Additional table of the longitudinal results, built ONLY from rows of NUMBERS.tsv."""
import re, pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
R1 = Path(__file__).resolve().parents[1]; OUT = R1 / "01_tables_out" / "2026-12-15_K29_reply-to-C46"
N = pd.read_csv(R1 / "03_ledger" / "NUMBERS.tsv", sep="\t", dtype=str).set_index("key")["value"]
est = lambda k: re.sub(r"\s*;\s*n \d+$", "", N[k]).replace("-0.", "−0.").replace(" to ", "–") if False else re.sub(r";\s*n \d+$", "", N[k])
rho = lambda k: re.match(r"rho (\S+ \([^)]*\))", N[k]).group(1)
rows = []
for name, p, s, n, later in (("DiOGenes", "gse141221_adipose", "gse141221", 107, "26 weeks after the 8-week diet"), ("Vink et al.", "gse77962_adipose", "gse77962", 46, "after 4 weeks at stable weight")):
    assert N[f"p7.within.{p}.retained"].endswith(f"n {n}")
    rows.append({"Cohort": name, "Participants with all visits": n, "First visit": "end of diet", "Later visit": later,
                 "Ratio of later to first change": est(f"p7.within.{p}.retained"), "Same direction, first visit in both halves": est(f"p7.within.{p}.same_sign_end_end"),
                 "Same direction, first against later visit": est(f"p7.within.{p}.same_sign_end_stable"),
                 "Correlation between halves, first visit in both": est(f"p7.within.{p}.rho_end_end"), "Correlation between halves, first against later visit": est(f"p7.within.{p}.rho_end_stable"),
                 "Correlation with bypass at 2 years, first visit": rho(f"p7.between.{s}:baseline_to_end_all3>bypass:baseline_to_end"),
                 "Correlation with bypass at 2 years, later visit": rho(f"p7.between.{s}:baseline_to_stable>bypass:baseline_to_end"),
                 "Difference (later minus first)": N[f"p7.diff.{p}.later_minus_end.bypass_2y"].split(";")[0],
                 "Ledger keys": f"p7.within.{p}.*; p7.between.{s}:*>bypass:baseline_to_end; p7.diff.{p}.later_minus_end.bypass_2y"})
assert N["p8.n"].startswith("35 women")
rows.append({"Cohort": "Kerr et al. (gastric bypass)", "Participants with all visits": 35, "First visit": "2 years", "Later visit": "5 years",
             "Ratio of later to first change": N["p8.retained_5y"], "Same direction, first visit in both halves": N["p8.same_sign_2y_2y"], "Same direction, first against later visit": N["p8.same_sign_2y_5y"],
             "Correlation between halves, first visit in both": N["p8.rho_2y_2y"], "Correlation between halves, first against later visit": N["p8.rho_2y_5y"],
             "Correlation with bypass at 2 years, first visit": "not applicable", "Correlation with bypass at 2 years, later visit": "not applicable", "Difference (later minus first)": "not applicable",
             "Ledger keys": "p8.n; p8.retained_5y; p8.same_sign_*; p8.rho_2y_*"})
t = pd.DataFrame(rows).astype(str).map(lambda x: re.sub(r"(?<![\w.])-(?=\d)", "−", x))
t.to_csv(OUT / "ADDITIONAL_FILE_longitudinal_draft1.tsv", sep="\t", index=False)
wb = Workbook(); ws = wb.active; ws.title = "Longitudinal"; ws.append(list(t.columns))
for r in t.itertuples(index=False): ws.append(list(r))
for row in ws.iter_rows():
    for c in row: c.font = Font(name="Arial", size=9, bold=c.row == 1); c.alignment = Alignment(wrap_text=True, vertical="top")
for col in ws.columns: ws.column_dimensions[col[0].column_letter].width = 24
wb.properties.creator = wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = "Additional file: longitudinal results (draft 1)"
x = OUT / "ADDITIONAL_FILE_longitudinal_draft1.xlsx"; wb.save(x)
b = pd.read_excel(x, dtype=str, keep_default_na=False); assert (b.values == t.values).all()
import sys; sys.stdout.reconfigure(encoding="ascii", errors="replace"); print(t.T.to_string())
