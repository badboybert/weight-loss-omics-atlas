# Adding a cohort to the atlas

Template version 1.1 (12 December 2026). Sections 3 and 4 were extended after six series were added with version 1.0.

A cohort enters the atlas as one table per comparison plus one line of description. No individual-level data are needed.

## 1. What qualifies
- Human participants sampled before and after an intervention intended to reduce body weight (or two randomized arms).
- One omic layer per table: transcriptome, proteome, methylome or metabolome.
- Each pair of samples comes from one person, or the effect is a published between-arm estimate.

## 2. The table (`cohort_table_template.tsv`)
One row per measured feature. Required columns: `feature`, `effect`, `n`, `p`. Recommended: `se`, `d`.
- `feature`: the label as measured (gene symbol, UniProt accession or assay target, CpG ID, metabolite name).
- `effect`: post minus pre, or intervention minus control. Positive means higher after the intervention.
- `se`: standard error of `effect`. `n`: participants (pairs) behind the row. `p`: two-sided p value.
- `d`: mean of the within-person change divided by its SD. Leave empty for between-arm effects.
- Missing values are empty, never 0. A feature that was not measured has no row.
- Report every measured feature, not only the significant ones.
The build adds the stable ID, the aliases (HGNC), the 95% interval and the false discovery rate.

## 3. The description (`cohort_description_template.tsv`)
One row per comparison. Write NR where neither the deposit nor the source reports a value; do not leave a cell empty.
- **Study:** name, layer, tissue, platform, accession, citation (with PMID or DOI), license, country, race or ethnicity.
- **Intervention:** intervention, intervention family (diet or lifestyle, bariatric surgery, drug, exercise), design, medication.
- **Timing:** time from the start of the intervention to the later sample, and the sampling phase. Choose the phase
  from the list below. Both usually need the paper, not the deposit.
  - during active weight loss; after the diet ended; at confirmed stable weight (say how it was confirmed);
    early after surgery (within six months); long after surgery (two years or more); NR.
- **Participants:** analysed n, sex, age, BMI, glycemic status, weight change at the later sample. Give each value for
  the analysed participants where the deposit allows. A value taken from the paper for the whole study is marked
  "as reported for the study".
- **Pairs:** how many pairs were deposited, how many were left out and why; whether pair identity was checked
  (see section 4); and whether participants are shared with another series (give its accession).

## 4. Rules for building the table
- **Groups.** Groups that received the same intervention are pooled into one table, and the description names them
  with their sizes. Groups that received different interventions get one table each.
- **Pair identity.** Before computing effects, check that the two samples of each pair come from one person:
  expression of sex-linked genes (XIST and Y-linked genes) must agree, and each baseline sample should correlate
  best with its own follow-up sample across genes whose expression differs strongly between people. Leave out pairs
  that fail, and report them. Where the platform does not allow the check, write "not established".
- **One feature per gene.** With several probes or transcripts for a gene, keep the one with the highest mean
  expression. Do not choose by the size or significance of the effect.
- **Two-color arrays.** Where the deposit holds log ratios to a reference, use the difference of the log ratios
  within a person; keep the first complete probe per gene in the platform's order, and say so under platform.
- **Missing sex, age or weight.** Sex may be given from expression and marked "by expression". Age, BMI and weight
  change are NR unless the paper gives them, and are then marked "as reported for the study".

## 5. Submitting
Open an issue in the repository with the two files attached, or a pull request that adds them under `incoming/`.
A cohort is listed after the table passes the build checks (finite values, one unit, sign convention, n present).
