"""K22: Bollepalli evidence row, reference rows, series table draft 2, all-panel xlsx from manuscript draft 16."""
import pandas as pd, shutil
from pathlib import Path
from openpyxl import load_workbook
R1 = Path(__file__).resolve().parents[1]; K = R1 / "01_tables_out" / "2026-12-12_K22_reply-to-C34-C36"
def xlsx(d, path, sheet):
    d.to_excel(path, index=False, sheet_name=sheet); wb = load_workbook(path); wb.properties.creator = "Bertrand Chin-Ming Tan"; wb.properties.lastModifiedBy = "Bertrand Chin-Ming Tan"; wb.save(path)
    assert pd.read_excel(path, dtype=str, keep_default_na=False).equals(d.astype(str).reset_index(drop=True)), path
# 1. evidence table
E = R1 / "03_ledger" / "COHORT_TABLE_evidence_long.tsv"; e = pd.read_csv(E, sep="\t", dtype=str, keep_default_na=False)
if not (e.field == "prior_work_value").any():
    shutil.copy(E, str(E) + ".bak_before_K22")
    e.loc[len(e)] = dict(group="PRIOR", panel="Bollepalli 2018 (not a panel)", field="prior_work_value", value_extracted="69 adipose genes altered from 0 to 5 months of weight loss (19 participants); 60 of these showed reversed expression in acquired obesity (26 BMI-discordant monozygotic twin pairs).",
        scope="source study", where="Bollepalli 2018 abstract (PMID 28978976; DOI 10.1038/ijo.2017.245)", evidence_quote="We found altered expression of 69 genes from 0 to 5' months (short-term) weight loss. Sixty of these genes showed reversed expression in acquired obesity (twins).",
        verdict="confirmed", corrected_value="", how_checked="PubMed abstract 28978976, read 2026-12-12 (K22); abstract only, full text not read")
    e.to_csv(E, sep="\t", index=False, lineterminator="\n")
# 2. references resolved on PubMed by the code side on 11-12 December
refs = pd.DataFrame([
 ("Bollepalli 2018", "28978976", "10.1038/ijo.2017.245", "Bollepalli S, Kaye S, Heinonen S, Kaprio J, Rissanen A, Virtanen KA, Pietiläinen KH, Ollikainen M. Subcutaneous adipose tissue gene expression and DNA methylation respond to both short- and long-term weight loss. Int J Obes (Lond). 2018;42(3):412-423.", "main text (Discussion)", "issue year 2018 (March); online 5 October 2017"),
 ("Poitou 2015", "25938420", "10.1371/journal.pone.0125718", "Poitou C, Perret C, Mathieu F, Truong V, Blum Y, Durand H, Alili R, Chelghoum N, Pelloux V, Aron-Wisnewsky J, Torcivia A, Bouillot JL, Parks BW, Ninio E, Clément K, Tiret L. Bariatric surgery induces disruption in inflammatory signaling pathways mediated by immune cells in adipose tissue: a RNA-Seq study. PLoS One. 2015;10(5):e0125718.", "main text (Results, Methods); GSE65540", ""),
], columns=["Short name", "PMID", "DOI", "Reference", "Cited in", "Note"])
refs.to_csv(K / "REFERENCES_resolved_K22.tsv", sep="\t", index=False, lineterminator="\n")
# 3. series table: mark the six series
s = pd.read_csv(R1 / "01_tables_out" / "2026-12-11_K20_reply-to-C27" / "ADDITIONAL_FILE_series_search_draft1.tsv", sep="\t", dtype=str, keep_default_na=False)
ra = pd.read_csv(R1 / "03_ledger" / "REGISTRY_added.tsv", sep="\t"); N = {p.split("(")[1].rstrip(")"): (p.split(" (")[0], int(n)) for p, n in zip(ra.panel, ra.n)}; assert len(N) == 6
NOTE = {"GSE282733": "; 4 of 54 pairs left out (samples exchanged in the deposit)", "GSE158850": "; identity of pairs not established", "GSE272137": "; pairs from sample titles"}
for g, (aid, n) in N.items():
    m = s.Accession == g; assert m.sum() == 1 and "not yet included" in s.loc[m, "Status"].iloc[0], g
    s.loc[m, "Status"] = "added to the atlas (atlas only; in no analysis)"; s.loc[m, "Before-and-after pairs"] = str(n)
    s.loc[m, "Reason or note"] = s.loc[m, "Reason or note"].iloc[0] + f"; atlas ID {aid}" + NOTE.get(g, "")
assert (s.Status.str.startswith("added to the atlas")).sum() == 6 and len(s) == 70
s.to_csv(K / "ADDITIONAL_FILE_series_search_draft2.tsv", sep="\t", index=False, lineterminator="\n"); xlsx(s, K / "ADDITIONAL_FILE_series_search_draft2.xlsx", "Series")
# 4. all-panel xlsx from manuscript draft 16
src = R1 / "02_drafts_in" / "2026-12-11_C35_K21-applied" / "ADDITIONAL_FILE_all_panels_draft16.tsv"; a = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
mine = pd.read_csv(R1 / "01_tables_out" / "2026-12-11_K21_reply-to-C29-C33" / "ADDITIONAL_FILE_all_panels_draft15.tsv", sep="\t", dtype=str, keep_default_na=False)
assert a.shape == mine.shape and list(a.columns) == list(mine.columns); diff = [(a.iloc[i, 0], c, mine.iloc[i][c], a.iloc[i][c]) for i in range(len(a)) for c in a.columns if a.iloc[i][c] != mine.iloc[i][c]]
pd.DataFrame(diff, columns=["panel", "column", "draft15_as_rebuilt", "draft16"]).to_csv(K / "all_panels_draft15_to_16_cells.tsv", sep="\t", index=False, lineterminator="\n"); print(a.shape, len(diff), "cells differ"); [print("  ", d[0][:28], "|", d[1], "|", d[2][:70], "->", d[3][:70]) for d in diff]
shutil.copy(src, K / src.name); xlsx(a, K / "ADDITIONAL_FILE_all_panels_draft16.xlsx", "All panels")
