# Atlas schema, version 1 (frozen 2026-12-10)

One long table per comparison (49 comparisons, 40 panels, four layers; source of the list: REGISTRY.tsv).
Columns marked NEW are not yet in `04_analysis/atlas/*.parquet` and are added by `build_atlas.py` in the full build.
A change to a column name, unit or sign convention after this date is a schema change and is logged in DECISIONS.md.

## Per-feature columns
| column | meaning |
|---|---|
| feature | label as measured: gene symbol, protein assay target, CpG ID, metabolite name |
| feature_id (NEW) | stable ID: Ensembl gene, UniProt accession, CpG ID, source metabolite ID |
| aliases (NEW) | previous and alias symbols from the annotation source (HGNC download); never hand-written |
| effect | signed effect, post minus pre (or intervention minus control for between-arm trials); unit in `effect_unit` |
| se | standard error of `effect`; empty where the source does not give one |
| ci_lo, ci_hi (NEW) | 95 % interval, effect +/- 1.96 se (t quantile where n is known and the panel was rebuilt) |
| n | participants (pairs) behind the row |
| p | p value, as published or from the paired t test |
| q | Benjamini-Hochberg FDR recomputed from p inside the comparison |
| d | standardized change, mean / SD of the within-person change; empty for published between-arm effects |

## Per-comparison columns (repeated on every row; also the registry)
panel, layer, tissue, intervention, comparison, set (primary / secondary / atlas only), identity_screened,
b_scope (scope of the reported weight loss, D28), effect_unit (NEW on the row; in REGISTRY.tsv now),
source (rebuilt / published), time_to_post (NEW), sampling_phase (NEW; one of the five labels in TERMS.tsv),
citation (NEW; first author, year, PMID), accession (NEW).

## Conventions
- Sign: positive = higher after the intervention. Between-arm trials: positive = higher in the intervention arm.
- Missing values are empty, never 0. A feature not measured in a comparison has no row.
- Proteome: one row per assay as published. The cross-panel view keys on UniProt and keeps the assay with the
  smallest p when a protein has several.
  CHANGED 2026-12-11 (schema 1.1, K18): the cross-panel view leaves out a protein with more than one assay in a
  panel (the published tables are sorted by p, so no choice among assays is effect-blind). Tables keep every assay.
- Methylome: tables are split into chunks by CpG ID prefix, with a lookup index (CpG -> chunk; gene -> CpGs).

## Site (static, no login)
Search by symbol, alias or ID; filters by layer, tissue, intervention, visit and set; per-feature table across
comparisons; per-comparison download (TSV); data dictionary (this file); "add a cohort" guide.
Every page shows the analysis version and the Zenodo version DOI it was built from.
