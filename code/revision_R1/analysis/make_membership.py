#!/usr/bin/env python3
"""Revision R1, D22: eligibility rules a-h applied to all 44 registry panels.
Judgements per rule are typed here from 03_ledger/COHORT_TABLE_evidence_long.tsv (the 'basis' column says which
field each rests on); n is read from the pair lists where the panel has been rebuilt at participant level and
otherwise typed from the evidence table / DECISIONS (source column says which).
P = pass, F = fail, ND = not determinable from the sources read, NA = not applicable.
Rules: a adults with overweight or obesity; b intervention intended to reduce body weight (diet, bariatric surgery,
weight-loss medication) with weight loss reported; c within-person comparison in intervention arms only, or a
randomized intervention-versus-control comparison; d post sample >= 4 weeks after the start and not within 30 days
of surgery; e effects for all measured features; f each participant counted once per layer and tissue;
g pair identity not contradicted by the data (after exclusions); h >= 20 participants in the analysed contrast.
Rule b is read as D23 words it ("with weight loss reported"): reported by the source for the cohort the panel comes
from. Where it is not reported for the analysed participants themselves, the reason column says so (column
b_scope). Checked by an independent skeptic pass (verify_c08/MEMBERSHIP_CHECK.txt), whose corrections are applied.
Output: ../03_ledger/MEMBERSHIP_44_panels.tsv and a summary printed (set sizes, floor range).
"""
import pandas as pd
from replib import HERE

LED = HERE.parent / "03_ledger"
built = pd.read_csv(HERE / "panels_built.tsv", sep="\t").set_index(["panel", "contrast"])["n_pairs"]
meth = lambda p: len(pd.read_csv(HERE / "panels_meth" / f"{p}.pairs.tsv", sep="\t"))
central = pd.read_csv(HERE / "panels_meth" / "central.pairs.tsv", sep="\t")
B = lambda p, c="baseline_to_end": int(built[(p, c)])

R = []  # panel, layer, tissue, intervention, n, n_source, a b c d e f g h(filled), set, reason / attributes
def add(panel, layer, tissue, interv, n, src, a, b, c, d, e, f, g, st, reason):
    R.append(dict(panel=panel, layer=layer, tissue=tissue, intervention=interv, n_analysed=n, n_source=src,
                  a=a, b=b, c=c, d=d, e=e, f=f, g=g, set=st, reason_and_attributes=reason))

PL = "pair list"; EV = "evidence table"; DEC = "DECISIONS (pass 4)"
# ---- transcriptome ----
add("liver_table (GSE83452)", "transcriptome", "liver", "diet (28) or bariatric surgery (25)", B("gse83452_liver"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary",
    "Rule b rests on the surgery route (BMI 40.2 -> 28.6 in the source's paired surgery group, n not stated); weight change of the diet route (28 of 53 pairs) is not reported. Two pairs flagged by one identity method only are kept.")
add("gse48452_liver_table", "transcriptome", "liver", "bariatric surgery", 13, EV, "P", "P", "P", "ND", "P", "P", "ND", "secondary",
    "Fewer than 20 participants; time to post sample not reported (rule d not determinable); not rebuilt, identity not screened.")
add("gse106737_liver_bariatric_table", "transcriptome", "liver", "bypass (21) or lifestyle (20)", 41, EV, "ND", "ND", "P", "P", "P", "F", "ND", "not used",
    "Same arrays as GSE83452 (37 of 41 pairs identical): duplicate, dropped under rule f.")
add("gse273902_blood_table", "transcriptome", "whole blood", "bariatric surgery (mixed)", 24, EV, "P", "ND", "P", "F", "P", "P", "ND", "secondary",
    "Post sample 8-22 days after surgery (rule d); weight not reported at that visit.")
add("gse28358_pbmc_diet_table", "transcriptome", "PBMC", "Mediterranean diet, no weight-loss aim", 18, DEC, "ND", "F", "P", "P", "P", "P", "P", "secondary",
    "No weight-loss aim and no weight change reported; BMI not reported; 18 pairs after four identity exclusions.")
add("gse193771_blood_exercise_table", "transcriptome", "whole blood", "exercise", 8, DEC, "F", "F", "P", "P", "P", "P", "P", "secondary",
    "Children aged 8-11; exercise without a weight-loss aim; 8 children after identity exclusions.")
add("gse310742_blood_glp1ra_table", "transcriptome", "blood neutrophils", "semaglutide, dose not reported", 11, EV, "ND", "ND", "P", "P", "P", "P", "ND", "secondary",
    "Fewer than 20 participants; weight change, dose, age and BMI not reported.")
add("adipose_table (GSE84046)", "transcriptome", "subcutaneous adipose", "25 % energy restriction, 12 weeks", B("gse84046_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Rule b met on whole-trial weight loss (about -9 kg); analysed-subset value not reported. Two protein arms pooled.")
add("gse141221_adipose_table", "transcriptome", "subcutaneous adipose", "800 kcal/day diet, 8 weeks", B("gse141221_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Rule b met on the source cohort (-11 %, n = 416); analysed-subset value not reported. Pairs 220 -> 211 after identity exclusions (11 participants named).")
add("gse43471_adipose_table", "transcriptome", "subcutaneous adipose", "diet or diet + exercise, 6 months", B("gse43471_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Diet arms only (-11.3 % and -9.4 %). The exercise-only arm (n = 14, -3.0 %) is a labelled secondary contrast.")
add("gse199063_adipose_table", "transcriptome", "subcutaneous adipose", "gastric bypass", B("gse199063_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Women only. Five-year contrasts have 36 and 35 pairs.")
add("gse77962_adipose_diet_table", "transcriptome", "subcutaneous adipose", "1,250 kcal/day 12 weeks or 500 kcal/day 5 weeks", B("gse77962_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Arm-level contrasts (24 + 24) are reported with their own n. One exchanged pair of arrays re-paired.")
add("gse107894_adipose_metformin_table", "transcriptome", "subcutaneous adipose", "metformin, crossover", 14, EV, "ND", "F", "P", "P", "P", "P", "ND", "secondary",
    "Drug trial without a weight-loss aim; fewer than 20 participants.")
add("gse224310_adipose_exercise_table", "transcriptome", "subcutaneous adipose", "endurance training", 9, EV, "ND", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise without a weight-loss aim; fewer than 20 participants; BMI not reported.")
add("gse70529_adipose_dose_table", "transcriptome", "subcutaneous adipose", "low-calorie diet to 16 % loss", B("gse70529_adipose"), PL,
    "P", "P", "P", "P", "P", "P", "P", "secondary", "Fewer than 20 participants (the only rule it fails). Sampled at stable weight. One baseline array flagged by one identity screen (see P16).")
add("gse157585_muscle_table", "transcriptome", "skeletal muscle", "resistance training +/- metformin", 47, EV, "F", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise and drug without a weight-loss aim; adults >= 65 years not selected for overweight (BMI 26).")
add("gse83352_muscle_exercise_table", "transcriptome", "skeletal muscle", "aerobic training, 8 months", 42, EV, "P", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise without weight loss (-0.4 kg).")
add("gse161643_muscle_bariatric_table", "transcriptome", "skeletal muscle", "gastric bypass", 12, EV, "P", "P", "P", "P", "P", "P", "ND", "secondary",
    "Fewer than 20 participants (the only rule it fails on the facts recorded); identity not screened.")
add("gse117070_muscle_exercise_table", "transcriptome", "skeletal muscle", "endurance training", 41, EV, "ND", "F", "P", "P", "P", "P", "ND", "not used",
    "Exercise without a weight-loss aim. Excluded from signed analyses in v12 (batch-confounded directions); carried as not used.")
add("gse60655_muscle_expression_table", "transcriptome", "skeletal muscle", "one-legged endurance training", 11, EV, "F", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise in lean young adults (BMI 24); fewer than 20 participants.")
# ---- methylation ----
add("gse60655_muscle_exercise", "methylation", "skeletal muscle", "one-legged endurance training", 17, EV, "F", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise in lean young adults (BMI 24); fewer than 20 participants.")
add("gse171140_muscle_exercise", "methylation", "skeletal muscle", "interval training, 4 weeks", 52, DEC, "ND", "F", "P", "P", "P", "P", "P", "secondary",
    "Exercise without a weight-loss aim; BMI not reported. 52 people after removing repeat blocks and three between-person pairs.")
add("gse114763_muscle_detraining", "methylation", "skeletal muscle", "resistance training then cessation", 8, EV, "F", "F", "P", "P", "P", "P", "ND", "secondary",
    "Exercise; not selected for overweight; fewer than 20 participants.")
add("gse193730_blood_exercise", "methylation", "whole blood", "exercise", 10, EV, "F", "F", "P", "P", "P", "P", "ND", "secondary",
    "Children aged 8-11; exercise without a weight-loss aim; fewer than 20 participants.")
add("directplus", "methylation", "whole blood", "calorie-restricted Mediterranean diets, 18 months", meth("directplus"), PL,
    "P", "P", "P", "P", "P", "P", "P", "primary", "Intervention arms only (weight change -2.8 % and -3.9 %; modest). Shares 24 analysed people with CENTRAL, who are counted here.")
n_cen = len(central)
add("central_emtab8956", "methylation", "whole blood", "low-fat or Mediterranean/low-carbohydrate diet, 18 months", n_cen - 24, "pair list (120) minus the 24 people also in the analysed DIRECT-PLUS arms (verify_step2)",
    "P", "P", "P", "P", "P", "P", "P", "primary",
    "NEW under D22. The 120 were selected by the source as the largest weight-losers per group (attribute: selected on weight response). Rule f: the 24 people also in the analysed DIRECT-PLUS arms are removed here (120 -> 96); the effect table still has to be rebuilt at 96.")
add("leipzig", "methylation", "whole blood", "bariatric surgery (mixed)", meth("leipzig"), PL, "P", "P", "P", "P", "P", "P", "P", "secondary",
    "Fewer than 20 participants (the only rule it fails).")
add("benton_sat", "methylation", "subcutaneous adipose", "gastric bypass", 15, EV, "P", "P", "P", "P", "P", "P", "ND", "secondary",
    "Fewer than 20 participants (the only rule it fails on the facts recorded); used for labelled look-ups (D25).")
add("drift2", "methylation", "whole blood", "behavioural weight loss, sample at 3 months", meth("drift2"), PL, "P", "P", "P", "P", "P", "P", "P", "primary",
    "Rule b met on a 47-person subset of the 62 (-6.2 %).")
add("predimed", "methylation", "peripheral white blood cells", "Mediterranean diet advice, 5 years", 24, "evidence table (two intervention arms of 12)", "P", "F", "P", "P", "P", "P", "ND", "secondary",
    "No weight-loss aim and no weight change in any arm. n and rule c describe the panel rebuilt on its two intervention arms (D16); the v12 table pooled the 12 controls.")
# ---- metabolome ----
add("bbs_metabolon", "metabolome", "serum", "bariatric surgery (three procedures)", 413, "evidence table (at most about 413 participants with a follow-up sample; 1,398 samples in the model)",
    "P", "P", "P", "P", "P", "P", "NA", "primary",
    "Published mixed-model estimates on 1,398 samples, not pairs; kept subject to D15 (comparison with the published supplement). Same trial as the By-Band-Sleeve proteome (different layer).")
add("bagheri", "metabolome", "plasma", "sleeve gastrectomy or bypass", 104, EV, "P", "P", "P", "P", "F", "P", "NA", "atlas only",
    "Only nominally significant compounds are listed (rule e); the estimate is a time trend over 0, 3 and 12 months.")
add("palau", "metabolome", "serum", "bypass or sleeve, sample at 6 months", 27, EV, "P", "P", "P", "P", "P", "P", "NA", "primary",
    "122 of 139 metabolites have all 27 pairs; the rest 15-26.")
add("mtbls218", "metabolome", "serum", "gastric bypass", 44, EV, "ND", "ND", "P", "ND", "F", "P", "NA", "not used",
    "No per-feature effects obtainable (excluded in v12).")
# ---- proteome ----
add("reversal_olink_bbs", "proteome", "serum", "bariatric surgery (three procedures), about 36 months", 118, EV, "P", "P", "P", "P", "P", "P", "NA", "primary",
    "Within-person. Rule b met on the whole trial only (PMID 40179925); the source states that weight change cannot be given for the analysed subset.")
add("reversal_somascan_direct", "proteome", "plasma", "total diet replacement vs best-practice care, 1 year", 292, EV, "P", "P", "P", "P", "P", "P", "NA", "primary",
    "Between-arm (146 + 146); summarized apart from within-person panels (D14). Sampled in weight-loss maintenance.")
add("reversal_emperor", "proteome", "plasma", "empagliflozin vs placebo (heart failure)", 1134, EV, "F", "F", "P", "P", "P", "P", "NA", "secondary",
    "Drug trial without a weight-loss aim; not selected for overweight; no weight outcome.")
add("step_semaglutide_proteome", "proteome", "serum", "semaglutide 2.4 mg vs placebo, 68 weeks", 1133, EV, "P", "P", "P", "P", "P", "P", "NA", "primary",
    "NEW under D23 (weight-loss medication). Between-arm; no drug-class interpretation. Weight change -15.5 vs -2.6 (unit not labelled in the source table) among 1,297 participants with clinical data; 1,133 analysed.")
add("nowak_metformin_proteome", "proteome", "plasma", "metformin", 98, EV, "F", "F", "P", "P", "P", "P", "NA", "secondary",
    "Drug without a weight-loss aim; two of three cohorts are healthy volunteers.")
add("bariatric_ms_proteome", "proteome", "plasma", "gastric bypass, sample labelled '3m'", 44, "evidence table (per-protein pairs 10-44; 202 of 503 proteins at 44)",
    "ND", "ND", "P", "ND", "P", "P", "ND", "secondary",
    "D24: weight change at the post sample, the meaning of '3m', age and BMI are not confirmed in a readable source; stays secondary until rules b and d are confirmed.")
add("liraglutide_proteome", "proteome", "plasma", "liraglutide 3 mg", 20, EV, "P", "P", "P", "P", "F", "P", "NA", "atlas only",
    "Only 151 proteins exported as significant (rule e).")
add("dapagliflozin_proteome", "proteome", "serum", "dapagliflozin", 57, EV, "ND", "F", "P", "P", "F", "P", "NA", "atlas only",
    "Only proteins passing a fold-change and significance filter (rule e); no weight-loss aim.")
add("yousri_rygb_2yr", "proteome", "plasma", "gastric bypass, 2 years", 204, "evidence table (per-protein paired n 191-201)", "P", "P", "P", "P", "P", "P", "NA", "primary",
    "NEW under D22. Within-person; 204 people, 191-201 pairs per protein. One cohort with yousri_rygb_12yr: counted once (rule f); the 2-year visit is the panel's primary contrast.")
add("yousri_rygb_12yr", "proteome", "plasma", "gastric bypass, 12 years", 204, "evidence table (per-protein paired n 191-201)", "P", "P", "P", "P", "P", "P", "NA", "primary (second visit of yousri_rygb_2yr)",
    "Same 204 people as the 2-year row: a later visit of one primary panel, used for durability; not an additional panel. Weight change at 12 years is reported for all surgery participants, not the 204.")

t = pd.DataFrame(R)
assert len(t) == 44, len(t)
t["h"] = ["P" if n >= 20 else "F" for n in t.n_analysed]
WHOLE = ["liver_table (GSE83452)", "adipose_table (GSE84046)", "gse141221_adipose_table", "drift2", "reversal_olink_bbs", "yousri_rygb_12yr"]
assert set(WHOLE) <= set(t.panel)
t["b_scope"] = ["source cohort or part of the panel, not the analysed participants" if p in WHOLE else "" for p in t.panel]
rules = list("abcdefgh")
t["rules_failed"] = t[rules].apply(lambda r: "".join(k for k in rules if r[k] == "F"), axis=1)
t["rules_not_determinable"] = t[rules].apply(lambda r: "".join(k for k in rules if r[k] == "ND"), axis=1)
prim = t.set.str.startswith("primary")
assert (t[prim][rules].isin(["P", "NA"])).all().all(), "a primary panel fails or lacks a rule"
others = t[~prim]
assert ((others.rules_failed != "") | (others.rules_not_determinable != "")).all(), "a non-primary panel passes every rule"
t = t[["panel", "layer", "tissue", "intervention", "n_analysed", "n_source"] + rules +
      ["rules_failed", "rules_not_determinable", "b_scope", "set", "reason_and_attributes"]]
t.to_csv(LED / "MEMBERSHIP_44_panels.tsv", sep="\t", index=False)

# floor range: the set of panels passing a-g (no F, no ND) is fixed; which minimum sizes give the same primary set?
ag = t[t[list("abcdefg")].isin(["P", "NA"]).all(axis=1)]
small = ag[~ag.set.str.startswith("primary")].n_analysed.max(); kept = ag[ag.set.str.startswith("primary")].n_analysed.min()
summ = {"registry_rows": len(t), "primary_rows": int(prim.sum()),
        "primary_panels": int((t.set == "primary").sum()),
        "secondary": int((t.set == "secondary").sum()), "atlas_only": int((t.set == "atlas only").sum()),
        "not_used": int((t.set == "not used").sum()),
        "pass_a_to_g": len(ag), "largest_panel_failing_only_h": int(small), "smallest_primary_panel": int(kept),
        "floor_values_giving_the_same_primary_set": f"{small + 1}-{kept}",
        "panels_failing_only_h": ag[~ag.set.str.startswith("primary")].panel.tolist(),
        "primary_panels_meeting_rule_b_on_source_cohort_only": WHOLE, "distinct_source_studies": 38}
import json
json.dump(summ, open(LED / "MEMBERSHIP_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
print(t[["panel", "n_analysed"] + rules + ["set"]].to_string())
