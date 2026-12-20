# Revision code (analysis of the revised manuscript)

This folder holds the code behind the revised manuscript, *Transient and lasting adipose responses to weight loss: a re-analysis of
public human intervention studies and a searchable multi-omic atlas*. The code of the earlier submitted analysis stays in
`code/analysis`, `code/figures` and `code/tables`.

- `analysis/` Python scripts, as they were run (68 files). `replib.py` holds the shared statistics; `make_numbers.py`
  builds the ledger of every reported number from the result files.
- `figures/` scripts that prepare the plot data and render Figs 1 to 7; the plot data are in `results/revision_R1/figure_data`.
- `atlas/` the builder of the web atlas (`build_site_data.py`), its pre-release check, the page and the add-a-cohort files.
- `checks_R/` the R scripts of the separate re-computations (205 files). The local project root in their paths is replaced by
  `<PROJECT>`; they are a record of the checks and are not arranged to run from this folder.
- `results/revision_R1/ledger/NUMBERS.tsv` every number quoted in the manuscript, with the file it was read from.
- `results/revision_R1/analysis_outputs/` the small result files the ledger reads (100 files under 5 MB).

Identifiers such as P7, D31, C14 or K09 in file names, ledger keys and comments are internal step labels of the revision (analysis
rules, logged decisions, dated requests and replies). In paths, `01_tables_out` and `02_drafts_in` are the folders of the tables
sent to, and the manuscript drafts received from, the writing of the paper; neither folder is part of this release.

## Layout the scripts expect

The scripts resolve paths from their own location and were run inside a project tree that is not part of this release:
`revision_R1/04_analysis` (scripts and outputs), `revision_R1/03_ledger`, `revision_R1/05_figures`, `revision_R1/06_atlas`, and
the downloaded public data under `data/`. Processed per-comparison tables are published in the atlas dataset record; the raw
inputs are the public deposits listed in the manuscript's Table 1 and Additional file.

## Which files hold which reported numbers

From the `source` column of the ledger (464 rows). Group = the leading label of the ledger key.

| Group | Rows | Result files (up to four) |
|---|---|---|
| n | 24 | panels_built.tsv; panels_meth/central.pairs.tsv; panels_meth/directplus.pairs.tsv; panels_meth/drift2.pairs.tsv |
| p12 | 37 | p12_v2.meta.json; p12_v2.tsv |
| p7 | 52 | p7_between.tsv; p7_diff.tsv; p7_extra_lipogenesis.tsv; p7_extra_rebound.tsv |
| registry | 11 | MEMBERSHIP_44_panels.tsv (make_membership.py); k16_facts.json |
| p12b | 4 | p12b_arms_vs_bypass.tsv |
| p14 | 7 | p14_summary.tsv |
| p16 | 9 | p16_step1.json; p16_step2.tsv |
| p17 | 14 | p17.meta.json; p17_enrichment.tsv; p17_opposition.tsv |
| p13 | 22 | p13.meta.json; p13_core_genes.tsv; p13_enrichment.tsv |
| central | 2 | central_rule_f.json |
| p2 | 6 | p2_liver.meta.json; p2_liver.tsv |
| p8 | 11 | p8.meta.json; p8_summary.tsv; p8_yousri.json |
| p13b | 6 | p13b_summary.tsv |
| k16 | 2 | k16_facts.json; p13_core_genes.tsv x p17_input_genes.tsv |
| p9 | 36 | p9_pairs.tsv; p9_panels.tsv |
| p15 | 8 | p15_direction.tsv |
| p6 | 12 | p6_summary.tsv |
| p5 | 18 | p5_groups.tsv; p5_signcheck.tsv |
| c13 | 13 | REGISTRY.tsv; c13_metsim_enzymes.tsv; c13_rows.json; p6_per_panel.tsv |
| design | 7 | source paper (PDF in the signature-pivot folder; text in 04_analysis/c13_pdftext/) |
| c13b | 13 | c13b_rows.json |
| p6v | 31 | p6v2_per_panel.tsv; p6v2_summary.tsv |
| k09 | 4 | k09_rows.json; k09_scd_example.tsv; metsim_rebuild_compare.json |
| p10 | 1 | p10.json |
| k10 | 3 | k10_rows.json |
| k11 | 4 | Goudswaard 2023 Sci Rep (PMID 38030643), full text PMC10686974; k11_rows.json |
| k12 | 2 | k12_rows.json |
| k18 | 14 | analysis scripts; k18_chance.json; k18_facts.json |
| p18 | 23 | p18_arms.json; p18_step1.json; p18_step2.json; p18_step2_all.json |
| k19 | 3 | search_hits.tsv; Additional file draft 9; search_log.json; search_series_status.tsv |
| k20 | 2 | value recorded at K20 (2026-12-11), before the six series of D61; retired, see k21.atlas.counts; value recorded at K20 (2026-12-11), before the six series of D61; retired, see k21.atlas_example.SCD |
| p19 | 26 | p19_oxphos.tsv |
| k21 | 9 | 05_figures/data/fig7b.tsv; 06_atlas/site/data/registry.json; REGISTRY_added.tsv; search_hits.tsv; Additional file draft 9 |
| p20 | 6 | p20_sex.json; p20_sex.json; p20_sex_genes.tsv; p20_sex.py; p20_sex.json |
| p21 | 10 | p21_gse65540.json; p21_gse65540.py; p21_gse65540.json |
| c43 | 2 | p18_build.json; Schutte 2022 (PMID 35102369) full text; panels/gse77962_adipose.samples.tsv |
| k29 | 6 | k29_denominator.tsv (k29_denominator.py) |
| k31 | 3 | k31_myeloid.json (k31_myeloid.py) |
| k32 | 1 | yousri_tables_s003.xlsx, Supplementary_Table9 (title and group sizes) |

## Scripts

| Script | What it does (from its own header) |
|---|---|
| `build_atlas.py` | Revision R1, P1 (registry), P11 (atlas long table), P5 (per-layer summaries). REGISTRY: 03_ledger/REGISTRY.tsv, one row per panel and comparison, built from MEMBERSHIP_44_panels.tsv (set, rules, identity screen) plus the effect-tab |
| `build_cohort_table_all.py` | Revision R1, D38: all-panel cohort table for the Additional file, DERIVED from the evidence table (no hand-typed cell). One row per registry panel (44 rows; the two Yousri visits are two rows of one panel = 43 panels). Cell = corre |
| `build_functional_class.py` | Revision R1, D46 (K19): rebuild the functional-class annotations from one named source, by script. Source: UniProtKB human reviewed entries, data/features/raw/uniprot_human.tsv.gz (downloaded 2026-06-22; columns primary gene name,  |
| `build_k21.py` | Revision R1, K21 (D61): the series found by the dated search, built for the atlas through the add-a-cohort template. For each RNA series: expression on a log2 scale (counts -> CPM, or TPM as deposited; a gene is kept if the value i |
| `build_k21_meth.py` | Revision R1, K21 (D61): GSE272137, skeletal-muscle methylation (EPIC), before and 52 weeks after bariatric surgery. Deposited ComBat-normalised beta values; effect = mean within-person difference in beta (post - pre), paired t. Pai |
| `build_meth_panels.py` | Revision R1, P3 / P3' / P4': blood methylation panels rebuilt at participant level from the beta matrices. Per panel: within-person change in beta (post - pre) per CpG and participant. directplus MED + green-MED arms only (HDG cont |
| `build_metsim_reference.py` | Revision R1 (C14 request 8): rebuild the METSIM adipose BMI reference from the GEO deposit, with a script. Input : data/features/raw/GSE70353_series_matrix.txt.gz (log2 expression; BMI per sample in the characteristics), data/featu |
| `build_panels.py` | Revision R1, plan P1-P4: rebuild the adipose and liver expression panels at participant level. One rule for every panel: * values on a log2 scale; a gene is represented by its probe (or Ensembl ID) with the highest mean expression  |
| `c13_rows.py` | Revision R1, rows asked for in C13 (2026-12-10). Deterministic; no resampling. Output: c13_rows.json, c13_metsim_enzymes.tsv 1. METSIM adipose (GSE70353, 770 men): association of expression with BMI for the lipogenic enzymes and LE |
| `c13b_rows.py` | Revision R1, rows asked for in C13 item 7 (2026-12-10). Deterministic. Output: c13b_rows.json 1. Chance level for the obesity-direction shares (P15): with p_A = share of the changed features (with a reference) that rose and p_B = s |
| `central_rule_f.py` | Revision R1, D24 / rule f: CENTRAL without the people who are also in the ANALYSED DIRECT-PLUS arms. The 40 shared people come from pass4_T2_matches.json; those whose DIRECT-PLUS individual is in the current DIRECT-PLUS pair list ( |
| `check_drift2_replicates.py` | DRIFT2 (GSE240184): are the four repeated column names technical replicates of the same person, and is each participant's baseline/3-month pair one person? Uses the 2,000 most variable of the first 150,000 probes (dominated by SNP |
| `dataset_search.py` | Revision R1, D47 (K19): dated, documented dataset search as a completeness check of the registry. Repositories: GEO DataSets (NCBI E-utilities, db=gds, series only), BioStudies/ArrayExpress, PRIDE. MetaboLights was NOT searched. Ev |
| `identity_check.py` | Revision R1: are a participant's samples one person? Second method, independent of the R check's. The R check ranked genes by between-person ICC, which uses the deposited labels. Here the genes are fixed in advance: common germline |
| `identity_check2.py` | Revision R1: second look at the pairs the R check flagged as not one person (verify_step2). Method (no gene ranking by person labels): centre every gene within visit, keep the 2,000 genes with the highest remaining variance excludi |
| `identity_genes.py` | Person-specific genes used by the identity screen; copied by script from identity_check.py (K21). |
| `k09_rows.py` | Revision R1, rows asked for in C14 (K09). Output: k09_rows.json. (5d) metabolome: By-Band-Sleeve (Metabolon, serum) against Bagheri (Metabolon, plasma), metabolites matched by exact lower-cased name; discovery = FDR < 0.05 in the f |
| `k10_rows.py` | Revision R1, K10 (2026-12-10): two intervals the figure legends (C16) ask for and no file held. 1. Fig. 5a: Spearman correlation of standardized change between the two Vink arms (LCD, VLCD; 24 each), 95% interval = estimate +/- 1.9 |
| `k11_rows.py` | Revision R1, K11 (2026-12-10): four quoted values that had no sheet row (focused check, must-fix 4). Deterministic. Output: k11_rows.json |
| `k12_additional_file.py` | Revision R1, K12: apply the checked corrections (verify_k12/FINDINGS.md) to the manuscript Additional file draft 1 and write draft 2 as TSV and .xlsx, plus a change list. Every edit asserts the old cell, so a changed draft refuses |
| `k12_atlas_ids.py` | Revision R1, K12: proposed clean atlas IDs (cohort_tissue_layer) for the 41 registry panel names. Proposal only: the registry, the atlas files and the drafts keep the legacy names until the author approves (applied at the atlas bui |
| `k12_rows.py` | Revision R1, K12: baseline values for the participants analysed in Leipzig (16) and Landen et al. (52). Deterministic. Output: k12_rows.json |
| `k13_evidence_and_file.py` | Revision R1, K13. (1) Evidence table: record the three source readings that so far lived only in the K10 checker's report (Vink HOMA-IR, Campbell HOMA-IR by arm, DIRECT-PLUS pooled BMI and diabetes share) as corrected_value on the  |
| `k16_build.py` | Revision R1, K16. (1) evidence table: analysed-set sex and age for Lefebvre (53 pairs) and DIRECT-PLUS (167), from the K10 checker's R output over the built panels (verify_k10_table1/k10_table1_b_cells.out), re-derived here for Lef |
| `k17_build.py` | Revision R1, K17: Additional file draft 9 = manuscript draft 8 with four country cells corrected (verify_k17), and the .xlsx. |
| `k18_chance.py` | Revision R1, K18 (C25 section 2): chance share of features with one direction in all k cohorts, prod(p_k) + prod(1 - p_k), p_k = share of features that rose in cohort k, over the features measured in all k (same sets as P5 in build |
| `k20_build.py` | Revision R1, K20 (reply to C27): .xlsx of Additional file all panels (draft 11, with the Schutte row), the series table as an Additional file, and the annotation tables as used, staged for the revision release (nothing published). |
| `k21_ingest.py` | Revision R1, K21 (D61): enter the template files of 06_atlas/incoming/ into the atlas, as the build would for an outside submission. For each cohort: the build checks of ADD_A_COHORT.md (required columns, finite values, n present,  |
| `k22_build.py` | K22: Bollepalli evidence row, reference rows, series table draft 2, all-panel xlsx from manuscript draft 16. |
| `k23_build.py` | K23: Poitou source rows, all-panel xlsx from manuscript draft 17, series table draft 3. |
| `k28_build.py` | Revision R1, K28: the all-panel Additional file .xlsx from manuscript draft 20 (cells unchanged), read back equal. |
| `k29_build.py` | Revision R1, K29: the all-panel Additional file .xlsx from manuscript draft 21 (cells unchanged), read back equal. |
| `k29_denominator.py` | Revision R1, K29 check 3a: is the signed denominator of each split-half ratio far from zero? Diagnostic only; no reported number changes. Same seeds and split order as p7_stable.py and p8_durability.py, so the ratio medians must re |
| `k29_longitudinal_table.py` | Revision R1, K29 (K27 Q16): Additional table of the longitudinal results, built ONLY from rows of NUMBERS.tsv. |
| `k31_myeloid.py` | K31 (author's exception to D56, 16 Dec 2026): did the 83 neutrophil-degranulation genes among the 747 genes that fell after the diet (p17) rise during the diet? Same design as c13b.opposition_independent: sign of the mean end-of-d |
| `make_membership.py` | Revision R1, D22: eligibility rules a-h applied to all 44 registry panels. Judgements per rule are typed here from 03_ledger/COHORT_TABLE_evidence_long.tsv (the 'basis' column says which field each rests on); n is read from the pai |
| `make_numbers.py` | Revision R1: the numbers sheet. Every value the manuscript may quote, read from the result file that holds it. Nothing is typed here. Output: ../03_ledger/NUMBERS.tsv (key, value, unit, status, source). Re-run after any analysis re- |
| `ora.py` | Revision R1: over-representation analysis shared by P13 and P17 (one method, fixed in the analysis plan). Hypergeometric upper tail; terms with 15-500 genes inside the stated universe; BH FDR across the terms tested, per library an |
| `p10_bbs_metabolome.py` | Revision R1, P10: By-Band-Sleeve metabolome, published estimates (Sunderland 2026, PLoS Med, PMID 42981445, S2 Table, Model 1 (BBS)) against the preprint table used in v12 (data/metabolome/bbs_reversal_metabolon.tsv, 952 Metabolon  |
| `p12_replication.py` | Revision R1, plan P12 (+ the P14 ceiling, one computation): adipose replication between cohorts. Universe: genes measured in all five adipose panels; FDR recomputed inside that universe. For every ordered pair discovery -> replicat |
| `p12_v2.py` | Revision R1, P12 (+ P14 ceiling), second version after the independent check of 2026-12-09. Changes from p12_replication.py: intervals with both cohorts resampled (replib.agree); no pass/fail rule, `chance` reported instead; input  |
| `p13_core.py` | Revision R1, P13: the shared responsive core (definition fixed in the analysis plan before any run). Core = genes with FDR < 0.05 and the same sign in at least 3 of the 4 diet panels and not FDR < 0.05 in the opposite direction in  |
| `p13b_lookup.py` | Revision R1, P13b (descriptive look-up of the P13 core genes in other layers; no new model) and the plasma part of P8 (Yousri, 2 and 12 years, with the P8' sign rule). Proteins: the gene's protein in each plasma/serum panel, kept a |
| `p14_downsample.py` | Revision R1, P14 (with the D22 amendment): what a cohort of n participants recovers. GSE141221 (211 participants, baseline -> end of diet), P12 gene universe. For each size n and each of S draws: n participants drawn without replac |
| `p14_liver.py` | Revision R1, P14 remainder: liver panel (GSE83452, 53 pairs, both routes) downsampled to n = 22 against the disjoint remaining 31; 200 draws; same statistics as p14_downsample.py. All liver genes. Output: p14_liver.tsv |
| `p16_step1.py` | Revision R1, P16 (GSE70529 test), STEP 1 ONLY: identity screen of the GSE70529 arrays and the two reference distributions. This script never computes a GSE70529 response or its correlation with bypass; it reads GSE70529 only for (a |
| `p16_step2.py` | Revision R1, P16 (GSE70529 test), STEP 2: the observed value, placed by the pre-set rule. Run only after step 1 is in DECISIONS.md. Reads the step 1 reference draws (n = 9) unchanged. For the reading without a participant (identity |
| `p17_enrichment.py` | Revision R1, P17: pathway enrichment of the shared undone component (pre-specified in DECISIONS, "addition P17"). Input genes: FDR < 0.05 for the change between the end of the diet and the later visit in BOTH three-visit cohorts (G |
| `p18_arms.py` | P18, for the Additional-file panel (C27 item 1): intervals for each diet arm, same method as p18_step2.py (2,000 resamples of participants within the arm; estimate +/- 1.96 bootstrap SD). No new test. |
| `p18_atlas.py` | Schutte et al. (GSE197285) as an atlas table and an all-panel row (C27 item 2). Validation only: found by the dated search after the core was fixed; in no analysis except the pre-specified P18 test. Writes the atlas parquet, the o |
| `p18_build.py` | Revision R1, P18 (GSE197285, Schutte 2022): build the panel. Pre-specification: DECISIONS.md, P18. Fasted arrays only. One probe per gene by highest baseline mean (probes whose GEO gene_assignment names exactly one symbol). Identit |
| `p18_identity2.py` | P18 identity screen with all four arrays of a participant (written to disk after the R check noted that p18_identity2.tsv had been made by an inline run; same code). Genes centred within visit x state, the two states averaged per  |
| `p18_step1.py` | P18 step 1: leave-one-cohort-out context for T1. Reads only the four existing diet panels (not GSE197285). For each cohort left out: core from the other three (same sign at FDR < 0.05 in all three; also >= 2 of 3 with none opposit |
| `p18_step2.py` | P18 step 2: the pre-specified tests T1-T4 in GSE197285 (DECISIONS.md, P18). Run after step 1 is logged. usage: python p18_step2.py [suffix] suffix "" (primary), "_all", "_strict" Intervals: participants resampled (2,000 draws; T3  |
| `p19_oxphos.py` | P19 (D59): oxidative-phosphorylation genes after diet and after bypass, per participant. Pre-specified in DECISIONS.md. |
| `p20_sex.py` | Revision R1, P20 (D62): women and men in DiOGenes, baseline to end of the low-calorie diet. Rule logged in 03_ledger/DECISIONS.md and committed (repo 9e641ae) before this ran. Sex: the deposit records none, so expression sex is use |
| `p21_gse65540.py` | P21 (D64): lipogenic-enzyme and respiratory-chain readouts in GSE65540 (Poitou 2015; adipose, 3 months after bariatric surgery). Rule committed before the series was downloaded (repo 9e641ae). A. d (mean within-person log2 change  |
| `p2_liver.py` | Revision R1, P2: liver (GSE83452), diet route versus surgery route, as a within-tissue intervention comparison. Statistics as P12 (replib.agree; participants of both routes resampled, B draws). Universe: all liver genes. Context: a |
| `p6_annotation.py` | Revision R1, P6 (as trimmed in plan v3): do gene annotations predict how strongly a gene responds? Panels: the four adipose diet cohorts, adipose 2 y after bypass, liver (both routes). One model per panel: outcome rank-normal /stan |
| `p6_annotation_v2.py` | Revision R1, P6 main model after D31 (2026-12-10): adds rank-normal between-person SD of baseline expression as a covariate. D31 was decided AFTER the first results (p6_annotation.py, expression only) were seen. Original header fol |
| `p7_diff.py` | Revision R1, additions asked for in request C08 (2c) and C09 (flags 2-4). 1. Difference between later-visit and end-of-diet agreement with bypass, per three-visit cohort: delta = rho(later visit, bypass) - rho(end of diet, |
| `p7_extra.py` | Revision R1, P7 additions (asked for in request C06): 1. Participant-level uncertainty for the within-cohort statistics: participants resampled with replacement, then the UNIQUE people drawn are split into disjoint halves  |
| `p7_stable.py` | Revision R1, P7: end of active weight loss versus weight-stable, same people (GSE141221 n=112, GSE77962 n=46). Gene universe: the P12 universe (genes measured in all five adipose panels), so values compare with P12. Part A, within  |
| `p8_durability.py` | Revision R1, P8: two and five years after gastric bypass (GSE199063), women with all three visits. P12 gene universe. Every comparison of two responses is made ACROSS disjoint halves of participants (A, B), so no sample is on both  |
| `p9_p15_proteome.py` | Revision R1, P9 (plasma proteome by design, D14) and P15 (direction relative to an independent BMI reference). Panels, keyed by UniProt (proteins with more than one assay in a panel are left out; K18), z = effect / SE (Yousri: the  |
| `pair_exclusions.py` | Two atlas tables recomputed with the sample-identity exclusions of P4' applied (D95, 17 December 2026). The submitted analysis paired all samples; the identity screen of 9 December 2026 found pairs that are not one person's before |
| `replib.py` | Revision R1: shared statistics for between-contrast agreement (P12, P7, P12b, P2, P8). A contrast is a genes x participants matrix of within-person log2 changes (post - pre). standardized change d = mean / SD of change; P from the  |
| `search_series_status.py` | Dated search of 2026-12-11 (D47, D51): one row per series that the search returned as a candidate, that the project ever named, or that is in the registry. Sources: search_screen_2026-12-11.tsv (metadata screen), search_named_seri |
