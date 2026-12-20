"""K23: Poitou source rows, all-panel xlsx from manuscript draft 17, series table draft 3."""
import pandas as pd, shutil
from pathlib import Path
from openpyxl import load_workbook
R1 = Path(__file__).resolve().parents[1]; K = R1 / "01_tables_out" / "2026-12-12_K23_reply-to-C37"
def xlsx(d, path, sheet):
    d.to_excel(path, index=False, sheet_name=sheet); wb = load_workbook(path); wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.save(path)
    assert pd.read_excel(path, dtype=str, keep_default_na=False).equals(d.astype(str).reset_index(drop=True)), path
E = R1 / "03_ledger" / "COHORT_TABLE_evidence_long.tsv"; e = pd.read_csv(E, sep="\t", dtype=str, keep_default_na=False)
if not (e.panel == "poitou_adipose_rna (GSE65540)").any():
    shutil.copy(E, str(E) + ".bak_before_K23"); W = "Poitou 2015 Results, first paragraph and Table 1 (PMID 25938420; PMC4418598)"; H = "PMC full text PMC4418598, read 2026-12-12 (K23)"
    for field, val, quote in [
        ("weight_change_at_post", "Mean BMI 46.5 (SD 5.6) before and 39.9 (SD 4.9) kg/m2 three months after surgery, P < 10^-4; n = 22 women. Body weight is not reported.", "Bariatric surgery resulted in a decrease of the mean body mass index (BMI) from 46.5 to 39.9 kg/m2"),
        ("age", "37.5 (SD 8.3) years", "The mean age of the 22 women participating in the study was 37.5 +/- 8.3 years."),
        ("glycemic_status", "Type 2 diabetes in 3 of 22 (13.6%) before surgery and 2 of 22 (9.1%) three months after", "Type 2 Diabetes 3 (13.6%) 2 (9.1%) NS"),
        ("procedures", "15 Roux-en-Y gastric bypass and 7 adjustable gastric banding; no significant time-by-procedure interaction (all FDR > 0.24)", "the surgical procedure included 15 Roux-en-Y gastric bypass (RYGB) and 7 adjustable gastric banding (AGB)"),
        ("source_reported_genes", "The source lists FASN and SCD among genes changed after surgery; it analysed 15,972 genes (mean count of at least 10 at either time) and reports 1,214 at FDR 5%.", "found differentially expressed in the present dataset, including ABCC6, ALDOC, B4GALT6, CCND2, CIDEA, EGFL6, ESR1, FADS1, FADS2, FASN, NQO1, SCD, SFRP4, SRPX and UCHL1")]:
        e.loc[len(e)] = dict(group="ADDED", panel="poitou_adipose_rna (GSE65540)", field=field, value_extracted=val, scope="analysed participants (the 22 women of the paper are the 22 pairs of the deposit)", where=W, evidence_quote=quote, verdict="confirmed", corrected_value="", how_checked=H)
    e.to_csv(E, sep="\t", index=False, lineterminator="\n")
print(len(e), "evidence rows")
src = R1 / "02_drafts_in" / "2026-12-12_C37_reader-and-K22-applied" / "ADDITIONAL_FILE_all_panels_draft17.tsv"; a = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False); assert a.shape == (51, 25)
shutil.copy(src, K / src.name); xlsx(a, K / "ADDITIONAL_FILE_all_panels_draft17.xlsx", "All panels")
s = pd.read_csv(R1 / "01_tables_out" / "2026-12-12_K22_reply-to-C34-C36" / "ADDITIONAL_FILE_series_search_draft2.tsv", sep="\t", dtype=str, keep_default_na=False)
m = s.Accession == "GSE65540"; assert m.sum() == 1 and s.loc[m, "Status"].iloc[0] == "added to the atlas (atlas only; in no analysis)"
s.loc[m, "Status"] = "added to the atlas; used only for two readouts logged before its download"
assert (s.Status == "added to the atlas (atlas only; in no analysis)").sum() == 5 and len(s) == 70
s.to_csv(K / "ADDITIONAL_FILE_series_search_draft3.tsv", sep="\t", index=False, lineterminator="\n"); xlsx(s, K / "ADDITIONAL_FILE_series_search_draft3.xlsx", "Series")
