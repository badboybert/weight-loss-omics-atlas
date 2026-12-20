#!/usr/bin/env python3
"""Revision R1, K20 (reply to C27): .xlsx of Additional file all panels (draft 11, with the Schutte row), the series table
as an Additional file, and the annotation tables as used, staged for the revision release (nothing published)."""
import hashlib, shutil, time
import pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
R1 = Path(__file__).resolve().parent.parent; K = R1 / "01_tables_out" / "2026-12-11_K20_reply-to-C27"; F = R1.parent / "data" / "features"
def xlsx(df, path, title, widths=28):
    wb = Workbook(); ws = wb.active; ws.title = "table"; ws.append(list(df.columns))
    for r in df.itertuples(index=False): ws.append(list(r))
    for c in ws[1]: c.font = Font(bold=True); c.alignment = Alignment(wrap_text=True, vertical="top")
    for row in ws.iter_rows(min_row=2):
        for c in row: c.alignment = Alignment(wrap_text=True, vertical="top")
    for i in range(1, ws.max_column + 1): ws.column_dimensions[get_column_letter(i)].width = widths
    ws.freeze_panes = "B2"; wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.properties.title = title; wb.save(path)
    back = pd.read_excel(path, dtype=str, keep_default_na=False); assert back.shape == df.shape and (back.values == df.values).all(), path.name
a = pd.read_csv(K / "ADDITIONAL_FILE_all_panels_draft11.tsv", sep="\t", dtype=str, keep_default_na=False); assert len(a) == 45
xlsx(a, K / "ADDITIONAL_FILE_all_panels_draft11.xlsx", "Additional file: all panels (draft 11)")
s = pd.read_csv(R1 / "04_analysis" / "search_series_status.tsv", sep="\t", dtype=str, keep_default_na=False); assert len(s) == 70 and s.accession.is_unique
s = s.rename(columns={"accession": "Accession", "repository": "Repository", "tissue_layer": "Tissue and omic layer", "design": "Design", "pairs": "Before-and-after pairs", "status": "Status", "note": "Reason or note",
                      "meets_primary_size_20": "At least 20 pairs", "returned_by_search": "Returned by the search"})
s.to_csv(K / "ADDITIONAL_FILE_series_search_draft1.tsv", sep="\t", index=False, lineterminator="\n"); xlsx(s, K / "ADDITIONAL_FILE_series_search_draft1.xlsx", "Additional file: series found by the dated search (draft 1)", 24)
# annotation tables as used (D53, D55), staged
S = R1 / "08_release_staging" / "annotations"; S.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(F / "transcriptome_local.tsv", sep="\t"); e = t[t.has_eqtl == 1][["gene", "eqtl_n_cs", "eqtl_max_pip", "eqtl_F"]]; assert len(e) == 1432, len(e)
e.to_csv(S / "liver_cis_eqtl_genes.tsv", sep="\t", index=False, lineterminator="\n")
shutil.copyfile(F / "druggability.tsv", S / "druggability_flag_as_used.tsv"); shutil.copyfile(R1 / "04_analysis" / "functional_class_rebuilt.tsv", S / "protein_class_uniprot.tsv")
md5 = lambda p: hashlib.md5(p.read_bytes()).hexdigest()
lines = ["# Annotation tables as used in the analysis", "", "Staged " + time.strftime("%Y-%m-%d") + " for the revision release; not yet published.", "",
         "| File | Rows | Source | md5 |", "|---|---|---|---|"]
for f, src in [("druggability_flag_as_used.tsv", "DGIdb interaction and category files, downloaded 2026-06-22; gene names as given by DGIdb"),
               ("protein_class_uniprot.tsv", "UniProtKB reviewed human entries, downloaded 2026-06-22; rule in build_functional_class.py"),
               ("liver_cis_eqtl_genes.tsv", "eQTL Catalogue, GTEx v8 liver credible sets (QTD000266); genes with at least one credible set")]:
    lines.append(f"| {f} | {len(pd.read_csv(S / f, sep=chr(9)))} | {src} | {md5(S / f)} |")
(S / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n"); print("\n".join(lines[4:]))
