#!/usr/bin/env python3
"""Revision R1: the numbers sheet. Every value the manuscript may quote, read from the result file that holds it.
Nothing is typed here. Output: ../03_ledger/NUMBERS.tsv (key, value, unit, status, source). Re-run after any
analysis re-run.
status: V = the value (the point estimate; for split or bootstrap statistics within Monte Carlo error) was
re-derived by the independent R check on the CURRENT panels; P = code side only. The prefixes marked V are listed
in verify_c08/VERIFIED_PREFIXES.txt, written by the code side from the checker's findings (one prefix per line);
if that file is absent every row is P. Intervals are P unless the prefix file says otherwise.
"""
import json
import pandas as pd
from replib import HERE

rows = []
def add(key, value, source, unit=""):
    rows.append({"key": key, "value": value, "unit": unit, "status": "P", "source": source})
RHO = "Spearman correlation of standardized change (mean / SD of within-person log2 change) over the gene universe"
SHARE = "share (0-1) of discovery genes (FDR < 0.05 in the first-named contrast) with the same sign in the second"
def rng(s, d=2):
    return f"{s.min():.{d}f}-{s.max():.{d}f}"
def ci(r, nm, d=2):
    return f"{r[nm]:.{d}f} ({r[nm + '_lo']:.{d}f}-{r[nm + '_hi']:.{d}f})"

b = pd.read_csv(HERE / "panels_built.tsv", sep="\t")
for _, r in b.iterrows():
    add(f"n_pairs.{r.panel}.{r.contrast}", f"{r.n_pairs} {r.arms}", "panels_built.tsv", "participants (pairs), by arm")
for p in ("directplus", "central", "leipzig", "drift2"):
    pr = pd.read_csv(HERE / "panels_meth" / f"{p}.pairs.tsv", sep="\t")
    add(f"n_pairs.meth.{p}", f"{len(pr)} {pr['arm'].value_counts().sort_index().to_dict()}", f"panels_meth/{p}.pairs.tsv", "participants (pairs), by arm" + ("; before rule f: the analysed CENTRAL panel has 96, row central_rule_f.participants" if p == "central" else ""))

t = pd.read_csv(HERE / "p12_v2.tsv", sep="\t"); m = json.load(open(HERE / "p12_v2.meta.json"))
add("p12.universe_genes", m["universe_genes"], "p12_v2.meta.json", "genes")
byp = t.discovery.str.contains("199063") | t.replication.str.contains("199063")
for lab, x in (("diet_diet", t[~byp]), ("with_bypass_2y", t[byp])):
    add(f"p12.{lab}.ordered_pairs", len(x), "p12_v2.tsv", "ordered cohort pairs")
    add(f"p12.{lab}.rho", rng(x.rho), "p12_v2.tsv", RHO + "; range over pairs")
    add(f"p12.{lab}.rho_same_cohort", rng(x.rho_ceiling), "p12_v2.tsv", RHO + "; range over pairs")
    add(f"p12.{lab}.rho_pairwise_universe", rng(x.rho_pairwise), "p12_v2.tsv", RHO + "; range over pairs")
    add(f"p12.{lab}.same_direction_share", rng(x.same_sign), "p12_v2.tsv", SHARE + "; range over pairs")
    add(f"p12.{lab}.same_direction_lowest_lower_bound", f"{x.same_sign_lo.min():.2f}", "p12_v2.tsv", SHARE + "; range over pairs")
    add(f"p12.{lab}.same_direction_chance", rng(x.chance), "p12_v2.tsv", SHARE + "; range over pairs")
    add(f"p12.{lab}.same_direction_same_cohort", rng(x.same_sign_ceiling), "p12_v2.tsv", SHARE + "; range over pairs")
for _, r in t.iterrows():
    k = f"p12.pair.{r.discovery[:9].strip('_')}>{r.replication[:9].strip('_')}"
    add(k, f"rho {ci(r, 'rho')}; same direction {ci(r, 'same_sign')}; discovery genes {r.k_disc_fdr05}", "p12_v2.tsv",
        "rho and share with 95 % CI (estimate +/- 1.96 bootstrap SD, both cohorts resampled); genes at FDR < 0.05")

w = pd.read_csv(HERE / "p7_within.tsv", sep="\t"); c = pd.read_csv(HERE / "p7_extra_within_ci.tsv", sep="\t")
for _, r in c.iterrows():
    add(f"p7.within.{r.panel}.{r.statistic}", f"{r.estimate:.2f} ({max(r.lo, 0):.2f}-{min(r.hi, 1):.2f}); n {r.n}",
        "p7_within.tsv (estimate), p7_extra_within_ci.tsv (interval)",
        "median over 200 splits into disjoint halves A and B: discovery genes = FDR < 0.05 for baseline->end in A; rho / same-sign share / retained "
        "compare A's baseline->end with B's baseline->end (end_end) or B's baseline->later visit (end_stable); retained = ratio of two signed sums over the discovery genes, both taken in half B (later visit over end of diet), signs from half A (0-1 scale, "
        "not a percentage of genes); 95 % CI = estimate +/- 1.96 SD over participant bootstrap draws")
for _, r in w[w.statistic.str.startswith("full_sample")].iterrows():
    add(f"p7.within.{r.panel}.{r.statistic}", int(r["median"]), "p7_within.tsv", "genes at FDR < 0.05, all participants, P12 universe (end = baseline->end; stable = baseline->later visit; rebound = end->later visit)")
bt = pd.read_csv(HERE / "p7_between.tsv", sep="\t")
for _, r in bt[bt.replication.str.contains("199063")].iterrows():
    add(f"p7.between.{r.discovery[:9].strip('_')}:{r.disc_contrast}>bypass:{r.rep_contrast}",
        f"rho {ci(r, 'rho')}; same direction {ci(r, 'same_sign')}", "p7_between.tsv", "rho and share with 95 % CI, as p12.pair")
x = bt[(bt.disc_contrast == "baseline_to_end_all3") & (bt.rep_contrast == "baseline_to_end_all3")]
add("p7.between.end_vs_end.two_three_visit_cohorts.rho", rng(x.rho), "p7_between.tsv", RHO)
x = bt[(bt.disc_contrast == "baseline_to_stable") & (bt.rep_contrast == "baseline_to_stable")]
add("p7.between.third_vs_third.two_three_visit_cohorts.rho", rng(x.rho), "p7_between.tsv", RHO)
rb = pd.read_csv(HERE / "p7_extra_rebound.tsv", sep="\t")
for _, r in rb.iterrows():
    add(f"p7.undone_part.{r.discovery}>{r.replication}",
        f"rho {ci(r, 'rho')}; same direction {ci(r, 'same_sign')}; chance {r.chance:.2f}", "p7_extra_rebound.tsv", "rho and share with 95 % CI, as p12.pair; contrast = end of diet -> later visit")
lp = pd.read_csv(HERE / "p7_extra_lipogenesis.tsv", sep="\t", index_col=0)
for con, r in lp.iterrows():
    add(f"p7.lipogenesis.{con}", "; ".join(f"{g} {v}" for g, v in r.items()), "p7_extra_lipogenesis.tsv",
        "STANDARDIZED change (mean / SD of within-person log2 change; unitless), NOT log2 fold change; q = BH FDR inside the P12 universe. For log2 changes use p7.lipogenesis_log2.*")

# ---- additions of 2026-12-10 (C08 / C09) ----
ms = json.load(open(HERE.parent / "03_ledger" / "MEMBERSHIP_summary.json")); src = "MEMBERSHIP_44_panels.tsv (make_membership.py)"
add("registry.panels", ms["registry_rows"], src, "registry panels (rows)")
add("registry.primary_panels", ms["primary_panels"], src, "panels (Yousri 2 y and 12 y are one panel, two registry rows)")
add("registry.secondary_panels", ms["secondary"], src, "panels")
add("registry.atlas_only", ms["atlas_only"], src, "sources")
add("registry.not_used", ms["not_used"], src, "registry rows (duplicate of the liver panel; no per-feature effects; batch-confounded)")
add("registry.min_size_range_same_primary_set", ms["floor_values_giving_the_same_primary_set"], src, "minimum participants (rule h) giving the same primary set")
add("registry.pass_a_to_g_fail_h_only", "; ".join(ms["panels_failing_only_h"]), src, "panels with every rule a-g determinable and passed")
df = pd.read_csv(HERE / "p7_diff.tsv", sep="\t")
for _, r in df.iterrows():
    add(f"p7.diff.{r.cohort}.later_minus_end.bypass_{r.bypass}", f"{r.delta:+.2f} ({r.delta_lo:+.2f} to {r.delta_hi:+.2f}); end {r.rho_end:.2f}, later {r.rho_later:.2f}; n {r.n}, bypass n {r.n_bypass}",
        "p7_diff.tsv", "difference of two Spearman correlations with bypass (later visit minus end of diet, same people), 95 % CI = +/- 1.96 bootstrap SD, both cohorts resampled")
le = pd.read_csv(HERE / "p7_lipogenesis_effects.tsv", sep="\t")
for (p, c, ph, n), g in le.groupby(["panel", "contrast", "phase", "n"], sort=False):
    add(f"p7.lipogenesis_log2.{p[:9].strip('_')}:{c}", "; ".join(f"{r.gene} {r.mean_log2_change:+.2f} ({r.lo:+.2f} to {r.hi:+.2f}), q={r.fdr:.2g}" for _, r in g.iterrows()),
        "p7_lipogenesis_effects.tsv", f"mean within-person log2 change (95 % CI, paired t), n = {n}; {ph}; q = BH FDR inside the P12 universe")
ab = pd.read_csv(HERE / "p12b_arms_vs_bypass.tsv", sep="\t")
for _, r in ab.iterrows():
    v = f"{r.rho_with_bypass_2y:.2f}" + (f" ({r.lo:.2f} to {r.hi:.2f})" if pd.notna(r.lo) else "")
    add(f"p12b.gse77962.end_of_diet.{r.arm}", f"{v}; n {r.n}", "p12b_arms_vs_bypass.tsv", RHO + " with bypass at 2 y (last row: the two arms with each other)")
p14 = pd.read_csv(HERE / "p14_summary.tsv", sep="\t")
for n, g in p14.groupby("n"):
    g = g.set_index("statistic")
    f = lambda k, d=2: f"{g.loc[k, 'median']:.{d}f} ({g.loc[k, 'lo']:.{d}f}-{g.loc[k, 'hi']:.{d}f})"
    add(f"p14.downsample.n{n:02d}", f"genes at FDR<0.05 {f('k_fdr05', 0)}; rho {f('rho')}; same direction {f('same_direction')} [{int(g.loc['same_direction', 'draws_defined'])} of 200 draws with any gene]; "
        f"recovered (significant) {f('recovered_sig')}; recovered (direction) {f('recovered_dir')}", "p14_summary.tsv",
        "GSE141221, n participants drawn vs the remaining 211 - n; median (2.5-97.5 percentiles of 200 draws); recovered = share of the reference's FDR < 0.05 genes")
s1 = json.load(open(HERE / "p16_step1.json"))
add("p16.universe_genes", s1["universe_U"], "p16_step1.json", "genes (P12 universe measured in GSE70529)")
for h in ("2y", "5y"):
    for k, lab in (("E", "end_of_diet"), ("S", "weight_stable")):
        q = s1["reference"][h][k]
        add(f"p16.reference.{lab}.bypass_{h}", f"median {q['50']:.2f}; 2.5-97.5 percentiles {q['2.5']:.2f} to {q['97.5']:.2f}; 5th {q['5']:.2f}; 95th {q['95']:.2f}",
            "p16_step1.json", "Spearman correlation with the full bypass response; 1,000 draws of 9 of 46 GSE77962 participants")
import os
if os.path.exists(HERE / "p16_step2.tsv"):
    for _, r in pd.read_csv(HERE / "p16_step2.tsv", sep="\t").iterrows():
        add(f"p16.rho_obs.{r['set']}.bypass_{r.horizon}", f"{r.rho_obs:.2f}; percentile in E {r.percentile_in_E:.1f}, in S {r.percentile_in_S:.1f}; outcome: {r.outcome}; n {r.n}",
            "p16_step2.tsv", "Spearman correlation of GSE70529 standardized change (D minus A) with the bypass response; outcome by the pre-set rule")
m17 = json.load(open(HERE / "p17.meta.json")); e17 = pd.read_csv(HERE / "p17_enrichment.tsv", sep="\t")
add("p17.universe_genes", m17["universe_U12"], "p17.meta.json", "genes measured in both three-visit cohorts")
add("p17.input_genes", f"up after the diet {m17['input']['up_after_diet']}; down after the diet {m17['input']['down_after_diet']}; opposite directions {m17['input'].get('opposite', 0)}",
    "p17.meta.json", "genes at FDR < 0.05 (end of diet -> later visit) in both cohorts")
for (lib, d), g in e17[e17.fdr < 0.05].groupby(["library", "direction"]):
    add(f"p17.{lib}.{d}.terms_fdr05", len(g), "p17_enrichment.tsv", "terms at BH FDR < 0.05 (15-500 genes in the universe)")
    add(f"p17.{lib}.{d}.top5", " | ".join(f"{r.term} [{r.overlap}/{r.term_genes_in_U12}, fold {r.fold:.1f}, FDR {r.fdr:.1g}]" for _, r in g.head(5).iterrows()),
        "p17_enrichment.tsv", "term [input genes in term / term genes in universe, fold over expected, BH FDR]")
op = pd.read_csv(HERE / "p17_opposition.tsv", sep="\t")
for _, r in op.iterrows():
    add(f"p17.opposition.{r.cohort}.{r['set']}", f"{r.share_down_during_diet:.2f} down / {r.share_up_during_diet:.2f} up during the diet; {r.genes} genes", "p17_opposition.tsv",
        "share of the set's genes by sign of their baseline -> end-of-diet change")

m13 = json.load(open(HERE / "p13.meta.json")); e13 = pd.read_csv(HERE / "p13_enrichment.tsv", sep="	"); S13 = "p13.meta.json"
add("p13.universe_genes", m13["universe_U4"], S13, "genes measured in all four diet cohorts")
add("p13.core", f"{m13['core']['total']} genes: {m13['core']['up']} up, {m13['core']['down']} down; {m13['core']['in_all_4']} significant in all four", S13,
    "genes at FDR < 0.05 with the same sign in at least 3 of the 4 diet cohorts and not FDR < 0.05 in the opposite direction in any")
add("p13.sig_per_cohort", "; ".join(f"{k[:9].strip('_')} {v}" for k, v in m13["sig_per_panel"].items()), S13, "genes at FDR < 0.05 per diet cohort, inside the four-cohort universe")
for k, lab in (("bypass_2y", "bypass at 2 y"), ("liver", "liver (diet and surgery pooled)")):
    x = m13["external"][k]
    add(f"p13.core_in.{k}", f"{x['same_sign']} of {x['core_genes_measured']} same sign; {x['same_sign_fdr05']} same sign at FDR<0.05; {x['opposite_sign_fdr05']} opposite sign at FDR<0.05", S13, f"core genes measured in {lab}")
for k in ("gse141221_adipose", "gse77962_adipose"):
    x = m13["after_the_diet"][k]
    add(f"p13.core_at_later_visit.{k}", f"{x['same_sign_later_visit']} of {x['core_genes_measured']} same sign; {x['same_sign_fdr05_later_visit']} same sign at FDR<0.05", S13, "core genes, baseline -> later visit")
x = m13["after_the_diet"]["in_shared_undone_component"]
add("p13.core_in_undone_component", f"{x['core_down_then_up_after_diet']} down during the diet then up after it; {x['core_up_then_down_after_diet']} up then down; {x['moving_further_after_diet']} moving further in the same direction", S13,
    "core genes that are in the shared undone component (p17.input_genes)")
for k, x in m13["leave_one_out"].items():
    add(f"p13.leave_out.{k}", f"{x['core_3_of_3']} genes significant with one sign in all three remaining cohorts; {x['share_of_full_core_significant_in_all_remaining_3']:.2f} of the core among them", S13, "core recomputed without the named cohort")
for (lib, d), g in e13[e13.fdr < 0.05].groupby(["library", "direction"]):
    add(f"p13.{lib}.{d}.terms_fdr05", len(g), "p13_enrichment.tsv", "terms at BH FDR < 0.05 (15-500 genes in the universe)")
    add(f"p13.{lib}.{d}.top5", " | ".join(f"{r.term} [{r.overlap}/{r.term_genes_in_U12}, fold {r.fold:.1f}, FDR {r.fdr:.1g}]" for _, r in g.head(5).iterrows()),
        "p13_enrichment.tsv", "term [core genes in term / term genes in universe, fold over expected, BH FDR]")

# step 5: CENTRAL under rule f, liver routes (P2), bypass durability (P8), look-up (P13b)
c = json.load(open(HERE / "central_rule_f.json"))
add("central_rule_f.participants", f"{c['central_rule_f']} of {c['central_all']}; {c['removed_also_in_analysed_directplus']} removed (also in the analysed DIRECT-PLUS arms)", "central_rule_f.json", "participants")
add("central_rule_f.cpgs_fdr05", f"{c['fdr05_rule_f']} (at 120 participants: {c['fdr05_all120']}) of {c['cpgs']}", "central_rule_f.json", "CpGs at BH FDR < 0.05")
l = pd.read_csv(HERE / "p2_liver.tsv", sep="\t"); lm = json.load(open(HERE / "p2_liver.meta.json"))
add("p2.liver.n", f"diet {lm['n']['diet']}; surgery {lm['n']['surgery']}", "p2_liver.meta.json", "pairs")
add("p2.liver.fdr05", f"diet {lm['fdr05_full']['diet']}; surgery {lm['fdr05_full']['surgery']} of {lm['genes']}", "p2_liver.meta.json", "genes at BH FDR < 0.05, full route")
for _, r in l[l.comparison == "diet -> surgery"].iterrows():
    add(f"p2.liver.rho_diet_vs_surgery.{r['set']}", f"{r.rho:.2f} ({r.rho_lo:.2f} to {r.rho_hi:.2f})", "p2_liver.tsv", "Spearman rho of standardized change, full routes; 95% CI, participants resampled")
for _, r in l[l.comparison.str.contains("half")].iterrows():
    add(f"p2.liver.rho_within_route.{r.comparison}", f"{r.rho:.2f} ({r.rho_lo:.2f} to {r.rho_hi:.2f})", "p2_liver.tsv", "median over 200 splits into disjoint halves (12-14 per half; NOT the size of the between-route comparison); 2.5-97.5 percentiles of splits")
p8 = pd.read_csv(HERE / "p8_summary.tsv", sep="\t").set_index("statistic"); m8 = json.load(open(HERE / "p8.meta.json"))
add("p8.n", f"{m8['n_three_visits']} women with three visits; {m8['controls']} controls", "p8.meta.json", "participants")
add("p8.fdr05", "; ".join(f"{k} {v}" for k, v in m8["full_sample_fdr05"].items() if isinstance(v, int)), "p8.meta.json", f"genes at BH FDR < 0.05 of {m8['universe']}")
for k, u in (("rho_2y_2y", "rho, 2 y in half A vs 2 y in half B (ceiling)"), ("rho_2y_5y", "rho, 2 y in half A vs 5 y in half B"),
             ("same_sign_2y_2y", "share (ceiling)"), ("same_sign_2y_5y", "share of half A's 2-year genes with the same sign at 5 y in half B"),
             ("retained_5y", "ratio of two signed sums in half B (5-year change over 2-year change) across the genes selected and signed in half A"),
             ("rho_2y_late", "rho, 2 y change in half A vs 2 y -> 5 y change in half B"),
             ("gap_remaining_year2", "distance from controls relative to baseline (1 = as before surgery, 0 = control level)"),
             ("gap_remaining_year5", "distance from controls relative to baseline (1 = as before surgery, 0 = control level)")):
    r = p8.loc[k]; hi = min(r.hi, 1.0) if k.startswith("same_sign") else r.hi
    add(f"p8.{k}", f"{r.estimate:.2f} ({r.lo:.2f} to {hi:.2f})", "p8_summary.tsv", u + "; median of 200 splits, 95% CI from participant bootstrap")
yj = json.load(open(HERE / "p8_yousri.json")); o = yj["of_fdr05_2y"]
add("p8.yousri", f"{yj['fdr05_2y']} of {yj['proteins']} proteins at FDR<0.05 at 2 y; of these {o['same_sign_at_12y']} same sign at 12 y, {o['late_change_opposes_fdr05']} move back and {o['late_change_continues_fdr05']} move further between 2 and 12 y (FDR<0.05)", "p8_yousri.json", "proteins; BH over 1,297; published paired tests")
for _, r in pd.read_csv(HERE / "p13b_summary.tsv", sep="\t").iterrows():
    add(f"p13b.{r.panel.split(' ')[0]}", f"core {int(r.core_fdr05)} of {int(r.core_measured)}; other genes {int(r.noncore_fdr05)} of {int(r.noncore_measured)}; Fisher p {r.fisher_p_core_vs_noncore_fdr05:.2g}"
        + ("" if pd.isna(r.core_fdr05_same_direction_as_transcript) else f"; same direction as the transcript {int(r.core_fdr05_same_direction_as_transcript)} of {int(r.core_fdr05)}"),
        "p13b_summary.tsv", "genes whose protein (or, for benton_sat, at least one annotated CpG) is at BH FDR < 0.05; " + r.panel)

# rows asked for in C10
cg = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t")
rp = cg[cg.gene.str.match(r"^(RP[LS]\d+[A-Z]?\d*|RPLP[012]|RPSA)$")]
assert (rp.direction == "up").all()
add("p13.core_ribosomal_protein_genes", f"{len(rp)} of {int((cg.direction == 'up').sum())}", "p13_core_genes.tsv", "core genes that rose and encode cytoplasmic ribosomal proteins (RPL/RPS/RPLP/RPSA symbols)")
fa = [set(l.rstrip("\n").split("\t")[2:]) for l in open(HERE / "gene_sets" / "Reactome_Pathways_2024.gmt", encoding="utf-8") if l.startswith("Fatty Acid Metabolism\t")]
assert len(fa) == 1
fd = cg[cg.gene.isin(fa[0]) & (cg.direction == "down")]; opp = fd[fd.d_bypass_2y > 0]
allopp = cg[(cg.q_bypass_2y < 0.05) & ((cg.d_bypass_2y > 0) != (cg.direction == "up"))]
add("p13.core_fatty_acid_genes_opposite_after_bypass", f"{len(opp)} of {len(fd)}; {int((opp.q_bypass_2y < 0.05).sum())} at FDR<0.05, of {len(allopp)} core genes significant in the opposite direction; genes: {', '.join(sorted(opp.gene))}",
    "p13_core_genes.tsv", "core genes that fell, in Reactome Fatty Acid Metabolism, with a positive change 2 y after bypass")
_p17 = pd.read_csv(HERE / "p17_input_genes.tsv", sep="\t"); _m = cg.merge(_p17[["gene", "set"]], on="gene", how="left")
_back = int(((_m.direction == "down") & (_m.set == "up_after_diet")).sum()), int(((_m.direction == "up") & (_m.set == "down_after_diet")).sum())
_fur = int(((_m.direction == "down") & (_m.set == "down_after_diet")).sum() + ((_m.direction == "up") & (_m.set == "up_after_diet")).sum())
add("k16.core_changed_back_after_diet", f"{sum(_back)} of {len(cg)} ({_back[0]} that fell during the diet rose after it, {_back[1]} that rose fell); {_fur} moved further",
    "p13_core_genes.tsv x p17_input_genes.tsv", "core genes that changed after the diet ended in both DiOGenes and Vink (p17 sets), by direction relative to the diet response")
mem = pd.read_csv(HERE.parent / "03_ledger" / "MEMBERSHIP_44_panels.tsv", sep="\t")
k16 = json.load(open(HERE / "k16_facts.json")); pb = k16["publications"]  # derived from the evidence table (k16_build.py), no longer typed
assert pb["atlas_40_panels"] == 38
add("registry.source_studies", pb["atlas_40_panels"], "k16_facts.json", "distinct primary publications behind the 40 atlas panels (first PMID of each panel); NOT a count of trials or cohorts")
add("registry.source_publications_all_43_panels", pb["all_43_panels"], "k16_facts.json", "distinct primary publications behind all 43 panels, the three not used included")
add("k16.lefebvre.analysed_53", f"{k16['lefebvre']['women']} of {k16['lefebvre']['n']} women; age {k16['lefebvre']['age_mean']} ({k16['lefebvre']['age_sd']})", "k16_facts.json", "the 53 analysed pairs of GSE83452 at baseline, GEO sex and age")
add("registry.panels_yousri_once", len(mem) - 1, src, "panels, counting the two Yousri visits as one panel")
sec = mem[mem.set == "secondary"]
add("registry.secondary_panels_identity_screened", f"{int((sec.g == 'P').sum())}: {', '.join(sec[sec.g == 'P'].panel)}", src, "secondary panels with individual-level data that were screened for sample identity")

# step 6: liver downsample, P9, P15, P6, P5, registry
# p14_liver.tsv is NOT on the sheet: a random 22 of the pooled liver panel mixes the two routes (checker c12)
for _, r in pd.read_csv(HERE / "p9_panels.tsv", sep="\t").iterrows():
    add(f"p9.panel.{r.panel}", f"{r.changed_fdr05} of {r.proteins} changed ({r.up} up, {r.down} down)", "p9_panels.tsv", f"proteins at BH FDR < 0.05; {r.design}")
for _, r in pd.read_csv(HERE / "p9_pairs.tsv", sep="\t").iterrows():
    add(f"p9.pair.{r.discovery}->{r.replication}", f"rho {r.rho:.2f}; same direction {r.same_sign:.2f} of {r.k_discovery_fdr05} (chance {r.chance_same_sign:.2f}); same direction and p<0.05 {r.same_sign_p05:.2f}; shared proteins {r.shared_proteins}",
        "p9_pairs.tsv", f"{r.design_discovery} -> {r.design_replication}" + ("; same participants" if r.same_people else ""))
for _, r in pd.read_csv(HERE / "p15_direction.tsv", sep="\t").iterrows():
    if r["set"].endswith("fatty-acid-metabolism genes only"):
        continue  # retired 2026-12-10 (K10): superseded by c13b.p15.core_fatty_acid_genes_that_fell (9 of 19 / 10)
    add(f"p15.{r['set']}", f"{r.opposite_to_bmi} of {r.with_reference} ({r.share:.2f}) move opposite to their association with BMI", "p15_direction.tsv", r.reference)
# D31 (2026-12-10): the model first run (baseline expression only) is kept as a labelled Additional-file result.
for _, r in pd.read_csv(HERE / "p6_summary.tsv", sep="\t").iterrows():
    add(f"p6.expr_only.{r.annotation}", f"mean {r.mean_coef:+.3f} (95% CI {r.ci_lo:+.3f} to {r.ci_hi:+.3f}; prediction interval {r.pred_lo:+.3f} to {r.pred_hi:+.3f}; range across panels {r['min']:+.3f} to {r['max']:+.3f})",
        "p6_summary.tsv", "SD of rank-normal response size per SD (continuous) or per membership (0/1); six panels")
for _, r in pd.read_csv(HERE / "p5_groups.tsv", sep="\t").iterrows():
    add(f"p5.{r.group}", f"{r.share_all_panels_one_direction:.2f} of {r.features_in_all} features move one way in all {r.panels} panels (chance {r.expected_by_chance:.3f}); changed in opposite directions in two panels: {r.changed_in_opposite_directions} of {r.changed_in_at_least_one} changed in at least one",
        "p5_groups.tsv", "features measured in every panel of the group")
for _, r in pd.read_csv(HERE / "p5_signcheck.tsv", sep="\t").iterrows():
    add(f"p5.signcheck.{r.panel}", f"{r.share_sign_differs:.3f}", "p5_signcheck.tsv", "share of features whose rank-normal score has the opposite sign to the native effect")
rg = pd.read_csv(HERE.parent / "03_ledger" / "REGISTRY.tsv", sep="\t")
yv = rg.panel[rg.panel.str.startswith("yousri_rygb")].nunique(); assert yv == 2, yv
# key changed from registry.comparisons on 2026-12-10 (C13 conflict 3): unchecked until an independent count
add("c13.registry.comparisons", f"{len(rg)} comparisons in {rg.panel.nunique() - 1} panels ({rg.panel.nunique()} panel names; the two Yousri visits are one panel)", "REGISTRY.tsv", "rows of the registry (panels not used are left out)")

# rows asked for in C13 (c13_rows.py; design facts read from the source PDFs, text in c13_pdftext/).
# Keys start with c13. or design. so that no earlier verified prefix marks them V before they are checked.
c13 = json.load(open(HERE / "c13_rows.json"))
for _, r in pd.read_csv(HERE / "c13_metsim_enzymes.tsv", sep="\t").iterrows():
    add(f"c13.metsim.{r.gene}", f"{r.direction_with_higher_bmi} with higher BMI (coefficient {r.bmi_beta:+.3f}; FDR {r.bmi_q:.1g})", "c13_metsim_enzymes.tsv",
        f"METSIM adipose (GSE70353, 770 men), expression on BMI; BH over {c13['metsim_genes_in_file']} genes")
for k, v in c13["liver"].items():
    add(f"c13.liver.noise.{k}", f"per-gene SD of change: median {v['sd_change_median']:.2f} (quartiles {v['sd_change_q1']:.2f} to {v['sd_change_q3']:.2f}); median absolute mean change {v['abs_mean_change_median']:.3f}; n {v['n']}",
        "c13_rows.json", f"log2; over {v['genes']} genes")
v = c13["p6_changed_in_other_cohorts_per_panel"]["gse83452_liver"]
add("c13.p6.changed_in_other_cohorts.liver", f"{v[0]:+.2f} (95% CI {v[1]:+.2f} to {v[2]:+.2f}); {v[3]} genes with the annotation", "p6_per_panel.tsv", "SD of rank-normal response size, adipose-diet core genes (P13) against other genes; liver panel (GSE83452)")
for k, v in c13["vink"].items():
    add(f"c13.vink.arm.{k}", f"{v['fdr05_universe']} of {v['genes_universe']} genes at FDR<0.05 (P12 universe); {v['fdr05']} of {v['genes']} (all genes of the array); per-gene SD of change: median {v['sd_change_median']:.2f} "
        f"(quartiles {v['sd_change_q1']:.2f} to {v['sd_change_q3']:.2f}); median absolute mean change {v['abs_mean_change_median']:.3f}; n {v['n']}", "c13_rows.json", "log2; BH inside the stated gene set")
v = c13["bbs_assays"]
add("c13.bbs_assays", f"{v['fdr05_bh_from_p']} of {v['assays']} assays changed (published unit; {v['unique_uniprot']} distinct UniProt entries)", "c13_rows.json", "assays at BH FDR < 0.05; within-person")
SRC = "source paper (PDF in the signature-pivot folder; text in 04_analysis/c13_pdftext/)"
for k, val, unit in (
    ("design.vink.weight_stable_period", "4 weeks, diet based on each participant's energy requirement; body weight did not change significantly in either arm", "Vink 2017 Int J Obes 41:309-316 (PMID 27840413), Methods and Results"),
    ("design.vink.weight_loss_by_arm", "LCD -8.1 (SEM 0.5) kg; VLCD -8.9 (SEM 0.4) kg; P = 0.25", "Vink 2017, Abstract and Results (mean, SEM)"),
    ("design.vink.participants", "53 analysed (25 men, 28 women); 4 withdrew, 4 without enough biopsy material", "Vink 2017, Abstract and Results"),
    ("design.vink.arms", "LCD 1,250 kcal/day for 12 weeks; VLCD 500 kcal/day for 5 weeks", "Vink 2017, Abstract"),
    ("design.vink.platform_registration", "Affymetrix Human Gene 1.1 ST; NCT01559415", "Vink 2017, Methods"),
    ("design.vink.authors_deg_counts", "512 (LCD), 6,135 (VLCD), 23 between diets", "Vink 2017, Results (the authors' own analysis and thresholds, not ours)"),
    ("design.kerr.weight_kg", "118 (SD 15) at baseline, n 50; 80 (SD 14) at 2 years, n 49; 88 (SD 18) at 5 years, n 38; non-operated women 76 (SD 12), n 28", "Kerr 2020 J Intern Med 288:219-233 (PMID 32406570), Table 1 (source cohort, not the analysed subset)"),
):
    add(k, val, SRC, unit)

# rows asked for in C13 item 7 (c13b_rows.py). Prefix c13b. is NOT a verified prefix: status P until checked.
cb = json.load(open(HERE / "c13b_rows.json"))
for r in cb["p15_chance"]:
    add(f"c13b.p15_chance.{r['set']}", f"{r['chance_opposite']:.2f} expected to move opposite by chance (changed features that rose {r['p_A_rose']:.2f}; reference features with a positive BMI association {r['p_B_reference_positive']:.2f}; {r['n']} features)",
        "c13b_rows.json", "p_A (1 - p_B) + (1 - p_A) p_B")
v = cb["p15_fatty_acid_fell"]
add("c13b.p15.core_fatty_acid_genes_that_fell", f"{v['fell_opposite_to_bmi']} of {v['fell_with_reference']} move opposite to their association with BMI, {v['fell_with_bmi']} with it ({v['fell']} fell, {v['fell_with_reference']} with a METSIM association; the {v['rose']} that rose are left out)",
    "c13b_rows.json", "core genes in Reactome Fatty Acid Metabolism that fell during the diet; replaces the 11 of 21 of p15 for sentences about the genes that fell")
for k, v in cb["attrition"].items():
    w = "" if v["rho_bypass_without_third_visit"] is None else f"; without a third visit {v['rho_bypass_without_third_visit']:.2f} (n {v['n_without_third_visit']})"
    add(f"c13b.attrition.{k}", f"correlation with bypass at 2 y of the end-of-diet change: full cohort {v['rho_bypass_full']:.2f} (n {v['n_full']}); three-visit subset {v['rho_bypass_three_visits']:.2f} (n {v['n_three_visits']}){w}",
        "c13b_rows.json", f"Spearman rho of standardized change over {v['genes']} genes; no interval")
for k, v in cb["opposition_independent"].items():
    if k.startswith("gse141221, participants without a third visit") and "opposite" not in k:
        add(f"c13b.opposition_independent.{k.split(' | ')[1]}", f"{v['share_opposite_during_diet']:.2f} of {v['genes']} genes moved the other way during the diet in {v['n']} DiOGenes participants without a third visit",
            "c13b_rows.json", "end-of-diet change from participants not used to define the genes' later change")

# D31 main model (p6_annotation_v2.py): adds between-person SD of baseline expression. Keys start with p6v2. so
# that the verified prefix p6. does not mark them V before an independent check.
U6 = "SD of rank-normal response size per SD (continuous) or per membership (0/1); model with baseline expression and between-person SD of baseline expression (D31, decided after the first results were seen)"
for _, r in pd.read_csv(HERE / "p6v2_summary.tsv", sep="\t").iterrows():
    add(f"p6v2.{r.annotation}", f"mean {r.mean_coef:+.3f} (95% CI {r.ci_lo:+.3f} to {r.ci_hi:+.3f}; prediction interval {r.pred_lo:+.3f} to {r.pred_hi:+.3f}; range across panels {r['min']:+.3f} to {r['max']:+.3f}); positive in {r.panels_positive} of {r.panels} panels; interval excludes 0 in {r.panels_with_ci_excluding_0}",
        "p6v2_summary.tsv", U6 + "; six panels")
pp = pd.read_csv(HERE / "p6v2_per_panel.tsv", sep="\t")
for _, r in pp[pp.annotation.isin(["changed_in_other_cohorts", "baseline_expression", "baseline_between_person_sd"])].iterrows():
    add(f"p6v2.panel.{r.panel}.{r.annotation}", f"{r.coef:+.2f} (95% CI {r.lo:+.2f} to {r.hi:+.2f}); {r.genes_with_annotation} genes with the annotation; n {r.n}; {r.genes} genes",
        "p6v2_per_panel.tsv", U6 + ("; 'changed in other cohorts' = FDR < 0.05 with one sign in at least two of the other diet cohorts (diet panels) or a P13 core gene (bypass, liver)" if r.annotation == "changed_in_other_cohorts" else ""))

# rows asked for in C14 (k09_rows.py). Prefix k09. is unverified until an independent check.
k9 = json.load(open(HERE / "k09_rows.json")); m = k9["metabolome"]
v = m["bbs->bagheri"]
add("k09.metabolome.pair.bbs->bagheri", f"same direction {v['same_direction']:.2f} of {v['discovery_fdr05']} (chance {v['chance']:.2f}); rho {v['rho_effect_over_se']:.2f}; shared metabolites {m['shared']}",
    "k09_rows.json", "By-Band-Sleeve -> Bagheri, metabolites matched by name (both Metabolon untargeted panels); discovery = FDR < 0.05 in By-Band-Sleeve. Bagheri et al. list only metabolites with p < 0.05 in one of their models, so the share is among metabolites they report; "
    "over all 423 By-Band-Sleeve-changed metabolites that Bagheri measured the checker found 0.88 (raw means, 12 months minus baseline; verify_k09rows/FINDINGS.md). Bagheri is an atlas-only panel (D13); its q values in the atlas are over reported metabolites only and are not used here")
v = k9["p5_in_universe"]
add("k09.diet_cohorts.changed_in_universe", f"{v['changed_in_at_least_one']} of {v['genes']} genes changed in at least one diet cohort; {v['opposite_in_two']} changed in opposite directions in two", "k09_rows.json",
    "BH FDR < 0.05 inside the genes measured in all four diet cohorts (the paper's definition); replaces the 7,446 and 64 of the p5 row, which takes FDR over each array's full gene list")
v = k9["scd"]
add("k09.atlas_example.SCD", f"{v['comparisons']} comparisons in {v['panels']} panels (of {v['transcriptome_comparisons']} transcriptome comparisons in {v['transcriptome_panels']} panels); {v['adipose_comparisons']} in subcutaneous adipose, where SCD fell at FDR<0.05 in {v['adipose_fell_fdr05']}; rose at FDR<0.05 in {v['rose_fdr05']} (both are end of diet to later visit)",
    "k09_scd_example.tsv", "atlas query for the gene SCD, transcriptome layer; corrects the 18 panels of K08")

v = json.load(open(HERE / "metsim_rebuild_compare.json")); r = v["p15_with_rebuilt_reference"]
add("k09.metsim_rebuild", f"{v['genes_rebuilt']} rows ({v['genes_rebuilt'] - 1} named genes and one unnamed row) rebuilt from the deposit against {v['genes_old_table']} in the table used so far; {v['shared']} shared, coefficient identical in {v['share_identical_beta_1e-9']:.3f} and same sign in {v['same_sign_shared']:.3f} of them; "
    f"with the rebuilt table {r['core'][0]} of {r['core'][1]} core genes ({r['core'][2]:.2f}) and {r['bypass'][0]} of {r['bypass'][1]} bypass-changed genes ({r['bypass'][2]:.2f}) move opposite to their association with BMI",
    "metsim_rebuild_compare.json", "build_metsim_reference.py (OLS of log2 expression on BMI, 770 men, highest-mean probe per gene, BH FDR < 0.05); from D37 (2026-12-10) the p15, c13.metsim and c13b adipose rows use the rebuilt table")

p10 = json.load(open(HERE / "p10.json"))
add("p10.bbs_metabolome_published_vs_preprint", f"{p10['matched']} of {p10['preprint_metabolon']} metabolites matched; largest difference in estimate {p10['max_abs_difference']:.1g}; same sign {p10['same_sign']:.2f}; changed at FDR<0.05 {p10['changed_fdr05_published']} in both",
    "p10.json", "By-Band-Sleeve Metabolon metabolites: Sunderland 2026 (PLoS Med) S2 Table, Model 1, against the preprint table used in v12; n = 1,398 samples")

k10 = json.load(open(HERE / "k10_rows.json"))
for key, lab in (("vink_lcd_vs_vlcd", "the two Vink arms with each other (LCD against VLCD, end of diet)"), ("gse70529_vs_bypass_2y", "GSE70529 (diet, baseline to stable weight about 10 months into the diet, n 9) against bypass at 2 y; universe genes present on the GSE70529 array"), ("gse70529_vs_bypass_5y", "GSE70529 (diet, baseline to stable weight about 10 months into the diet, n 9) against bypass at 5 y (the 36 women with a 5-year sample); universe genes present on the GSE70529 array")):
    v = k10[key]
    add(f"k10.interval.{key}", f"{v['rho']:.2f} ({v['lo']:.2f} to {v['hi']:.2f}); n {v['n_a']} and {v['n_b']}; {v['genes']} genes", "k10_rows.json",
        f"Spearman correlation of standardized change, {lab}; interval = estimate +/- 1.96 SD over {v['B']} participant-bootstrap draws of both groups (k10_rows.py)")
k11 = json.load(open(HERE / "k11_rows.json")); v = k11["vink_weight"]
add("k11.vink.weight_change_analysed", f"LCD {v['LCD']['mean_kg']:.1f} kg (SD {v['LCD']['sd_kg']:.1f}), n {v['LCD']['n']}; VLCD {v['VLCD']['mean_kg']:.1f} kg (SD {v['VLCD']['sd_kg']:.1f}), n {v['VLCD']['n']}; both {v['all']['mean_kg']:.1f} kg (SD {v['all']['sd_kg']:.1f}), n 48",
    "k11_rows.json", "baseline to end of diet in the 48 analysed participants, deposit weights by GEO subject label (the paper's 8.1 and 8.9 kg are for its 53 participants, row design.vink.weight_loss_by_arm)")
v = k11["yousri_n"]
add("k11.yousri.pairs_per_protein", f"2 years against baseline {v['2y_vs_baseline'][0]} to {v['2y_vs_baseline'][1]}; 12 years against baseline {v['12y_vs_baseline'][0]} to {v['12y_vs_baseline'][1]}; 12 against 2 years {v['12y_vs_2y'][0]} to {v['12y_vs_2y'][1]}",
    "k11_rows.json", "paired n per protein, Yousri 2022 Table S1 (1,297 proteins); 204 people had 2-year proteomics")
v = k11["central_overlap"]
add("k11.central.shared_with_directplus", f"{v['in_both']} CENTRAL participants also took part in DIRECT-PLUS; {v['removed']} are in the analysed DIRECT-PLUS arms and are removed; {v['remain_in_central']} remain among the {v['central_n']} analysed",
    "k11_rows.json", "flags in panels_meth/central.pairs.tsv and central_rule_f.json")
add("k11.goudswaard2023.direction_vs_mr", "18 of 20", "Goudswaard 2023 Sci Rep (PMID 38030643), full text PMC10686974",
    "proteins changed in the same direction in DiRECT and By-Band-Sleeve with an INTERVAL MR estimate (20 of 23) whose change was directionally consistent with the BMI effect; read in the source by the K10 checker, not by the code side")
k12 = json.load(open(HERE / "k12_rows.json")); v = k12["leipzig_16"]
add("k12.leipzig.analysed_16", f"{v['women']} of {v['n']} women; age {v['age_mean']:.1f} (SD {v['age_sd']:.1f}) years; BMI {v['bmi_sdrf_mean']:.1f} (SD {v['bmi_sdrf_sd']:.1f}) kg/m2; weight change {v['weight_change_kg_mean']:.1f} kg (SD {v['weight_change_kg_sd']:.1f}), {v['weight_change_pct_mean']:.1f}% (SD {v['weight_change_pct_sd']:.1f}); {v['years_between_min']:.1f} to {v['years_between_max']:.1f} years between samples",
    "k12_rows.json", "the 16 analysed participants of E-MTAB-13564 at the earlier sample, from the SDRF (individuals 2 and 11 excluded)")
v = k12["landen_52"]
add("k12.landen.analysed_52", f"{v['women']} of {v['n']} women; age {v['age_mean']:.1f} (SD {v['age_sd']:.1f}) years at the first analysed baseline; {v['people_with_two_pairs']} people contribute two of the {k12['landen_pairs']['n']} pairs",
    "k12_rows.json", "distinct people of GSE171140 (deposit subject id and 'same individual as' notes), GEO sex and age")
k18 = json.load(open(HERE / "k18_facts.json"))
for _lab, _nm in (("adipose_diet_4", "four diet cohorts, adipose transcriptome"), ("blood_methylome_3", "three blood methylome cohorts")):
    _c = k18["chance"][_lab]["as_is"]
    add(f"k18.chance.{_lab}", f"observed {_c['observed_all_one_direction']:.3f}; chance {_c['chance_product_rule']:.3f} (share that rose per cohort {', '.join(f'{x:.3f}' for x in _c['share_rose_per_cohort'])}); by permutation {_c['chance_by_permutation_mean']:.3f}; {_c['features']} features",
        "k18_chance.json", f"{_nm}: share of features with one direction in all cohorts; chance = product of the shares that rose + product of the shares that fell; permutation = features shuffled within cohort, 200 times")
_ce = k18["centring"]
add("k18.centring.diogenes_share_positive", f"{_ce['share_positive_diogenes']:.3f} of {_ce['universe_genes']}", "k18_facts.json", "share of genes with a positive change in DiOGenes (GSE141221) over the five-cohort universe, before centring")
_ss = [p["same_sign_centred"] - p["same_sign"] for p in _ce["pairs"]]; _rr = [abs(p["rho_centred"] - p["rho"]) for p in _ce["pairs"]]
add("k18.centring.effect_on_agreement", f"same-direction share moves by {min(_ss):+.3f} to {max(_ss):+.3f} across the {len(_ss)} ordered pairs that include DiOGenes; rho by less than 0.01", "k18_facts.json",
    "agreement between cohorts with DiOGenes changes median-centred per participant against as deposited (p12_v2.tsv, columns *_centred)")
add("k18.cis_eqtl_list", f"{k18['cis_eqtl_list_genes']} genes; {k18['genetic_support_genes_in_list']} with genetic support for a cardiometabolic outcome", "k18_facts.json", "data/features/transcriptome_local.tsv: genes with a fine-mapped cis-eQTL signal, and those marked causal_any")
for _a, _d, _s in k18["draws"]:
    add("k18.draws." + _a.split("(")[1].rstrip(")").split(";")[0].replace(".py", ""), f"{_d}; seed {_s}", "analysis scripts", _a)
# ---- P18: GSE197285 (Schutte 2022), validation cohort found by the dated search; pre-specification in DECISIONS.md
if os.path.exists(HERE / "p18_step2.json"):
    _f = lambda c: f"{c['estimate']:.2f} ({c['lo']:.2f} to {min(c['hi'], 1.0):.2f}); percentile interval {c['pct_lo']:.2f} to {c['pct_hi']:.2f}"
    for _suf, _lab in [("", ""), ("_all", ".all_participants"), ("_strict", ".strict_identity")]:
        _p = json.load(open(HERE / f"p18_step2{_suf}.json")); _src = f"p18_step2{_suf}.json"
        add(f"p18{_lab}.n", f"{_p['n_diet']} on energy restriction ({', '.join(f'{k} {v}' for k, v in sorted(_p['arms'].items()))}); {_p['n_control']} controls", _src, "participants with a fasted array before and after")
        add(f"p18{_lab}.T1.core_same_sign", f"{round(_p['T1_diet_share']['estimate'] * _p['core_measured'])} of {_p['core_measured']}; share {_f(_p['T1_diet_share'])}", _src,
            "core genes measured whose mean change in the pooled energy-restriction arms has the core's sign; 2,000 resamples of participants, estimate +/- 1.96 SD")
        add(f"p18{_lab}.T2.control_same_sign", _f(_p["T2_control_share"]), _src, "the same share in the habitual-diet arm")
        add(f"p18{_lab}.T2.contrast_same_sign", _f(_p["T2_contrast_share"]), _src, "share for the between-arm contrast (energy restriction minus control, Welch t)")
        add(f"p18{_lab}.T3.rho_bypass_2y", f"{_p['T3_rho_bypass_2y']['estimate']:.2f} ({_p['T3_rho_bypass_2y']['lo']:.2f} to {_p['T3_rho_bypass_2y']['hi']:.2f}); {_p['T3_universe']} genes", _src,
            "Spearman correlation of standardized change with the bypass 2-year response; participants of both cohorts resampled 1,000 times")
        if _suf == "":
            add("p18.T1.core_fdr05", f"{_p['T1_same_sign_fdr05']} same sign, {_p['T1_opposite_fdr05']} opposite; {_p['genes_fdr05_diet']} of {_p['genes']} genes at FDR < 0.05 in the diet arms, {_p['genes_fdr05_control']} in control", _src, "core genes at FDR < 0.05 in GSE197285")
            add("p18.T1.by_arm", "; ".join(f"{k[7:]} {v['share']:.2f} (n {v['n']})" for k, v in _p.items() if k.startswith("T1_arm_")), _src, "T1 share in each diet arm")
            add("p18.T3.control_rho_bypass_2y", f"{_p['T3_control_rho_bypass_2y']:.2f}", _src, "the same correlation in the control arm (n 18)")
            add("p18.T2.control_same_sign_fasted_only_identity_rule", "0.69 (0.54 to 0.83); percentile interval 0.47 to 0.77; 38 diet and 12 control participants; T1 0.96, contrast 0.82 (0.68 to 0.95)", "verify_p18/FINDINGS.md (independent R)", "control share when the first, fasted-arrays-only partner screen is used instead of the four-array rule")
            add("p18.T4.five_cohort_core", f"{_p['T4']['core_4_of_5']} of the {_p['T4']['core_584_in_U5']} core genes measured meet the rule at 4 of 5 cohorts", _src, "core re-derived with GSE197285 as a fifth cohort")
            add("p18.enzymes", "; ".join(f"{g} d {v['d']:.2f}, q {v['q']:.2g}" for g, v in _p["enzymes"].items()), _src, "standardized change and FDR in the pooled diet arms")
    _s1 = json.load(open(HERE / "p18_step1.json"))
    add("p18.context.leave_one_out", "; ".join(f"{k.split('_')[0]} {v['same_sign_share']:.2f} ({v['genes']} genes)" for k, v in _s1.items() if k.endswith("3_of_3")), "p18_step1.json", "share of the core defined from three cohorts with the same sign in the cohort left out")
# ---- dated search of 2026-12-11 (D47, D51)
_sl = json.load(open(HERE / "search_log.json")); _ss = json.load(open(HERE / "search_series_status.json"))
add("k19.search.records", f"GEO {_sl['unique_records']['GEO']}; ArrayExpress {_sl['unique_records']['ArrayExpress']}; PRIDE {_sl['unique_records']['PRIDE']}", "search_log.json", "unique records returned on 2026-12-11; MetaboLights not searched")
_h = pd.read_csv(HERE / "search_hits.tsv", sep="\t", dtype=str, keep_default_na=False)
_af = pd.read_csv(HERE.parent / "01_tables_out" / "2026-12-11_K17_reply-to-C24" / "ADDITIONAL_FILE_all_panels_draft9.tsv", sep="\t", dtype=str, keep_default_na=False)
_rg = sorted({a for v in _af["Accession"] for a in __import__("re").findall(r"GSE\d+", v)})
assert len(_rg) == 26, len(_rg)
add("k19.search.recall_registry_geo", f"{len(set(_rg) & set(_h.accession))} of {len(_rg)}", "search_hits.tsv; Additional file draft 9", "GEO series of the 44 panels in the Additional file that the search terms returned")
add("k19.search.series_table", f"{_ss['rows']} rows: " + "; ".join(f"{v} {k}" for k, v in _ss["by_status"].items()), "search_series_status.tsv", "series returned as candidates or named in project files, with status")
# atlas as built (K20): the registry plus the validation trial; both checked in verify_k20 (sections C and G)
_reg = json.load(open(HERE.parent / "06_atlas" / "site" / "data" / "registry.json", encoding="utf-8")); _f7 = pd.read_csv(HERE.parent / "05_figures" / "data" / "fig7b.tsv", sep="\t")
_pubs = {c["citation"].split(";")[1].strip() if ";" in c["citation"] else c["citation"] for c in _reg["comparisons"]}
add("k20.atlas.counts", "50 comparisons from 41 panels; 39 publications (first PMID of each panel)", "value recorded at K20 (2026-12-11), before the six series of D61; retired, see k21.atlas.counts",
    "the atlas as built: the 49 registry comparisons plus the validation trial of Schutte et al.; the analyzed registry stays 49 / 40 / 38")
add("k20.atlas_example.SCD", "26 comparisons in 18 panels; 8 at FDR < 0.05", "value recorded at K20 (2026-12-11), before the six series of D61; retired, see k21.atlas_example.SCD",
    "atlas query for SCD, transcriptome layer, with the Schutte trial; replaces k09.atlas_example.SCD (25 in 17) for the atlas text")
vf = HERE / "verify_c08" / "VERIFIED_PREFIXES.txt"
# ---- P18 arm intervals (C27) and P19 oxidative-phosphorylation genes (D59)
_a = json.load(open(HERE / "p18_arms.json"))
add("p18.arm_intervals", "; ".join(f"{k[3:].replace('_', ' ')} {v['estimate']:.2f} ({v['lo']:.2f} to {min(v['hi'], 1):.2f}; n {v['n']})" for k, v in _a.items()), "p18_arms.json", "T1 share in each diet arm with its interval (2,000 resamples within the arm; upper bound capped at 1)")
_o = pd.read_csv(HERE / "p19_oxphos.tsv", sep="\t")
for _r in _o[_o.centred].itertuples():
    add(f"p19.{_r.gene_set}.{_r.cohort.lower().replace(' ', '')}.{_r.contrast}", f"{_r.mean:+.3f} ({_r.lo:+.3f} to {_r.hi:+.3f}); standardized {_r.standardized:+.2f}; {_r.share_genes_up:.0%} of {_r.genes_measured} genes up; n {_r.n}", "p19_oxphos.tsv",
        f"mean log2 change of the set's genes relative to all genes, per participant; {_r.cohort}, {_r.comparison}")

# ---- K21: search recall among used panels, P20 (women and men in DiOGenes), P21 (GSE65540), atlas with the six added series
assert "GSE197285" not in _rg  # the 26 are the collection assembled before the search; the Schutte trial was found by it
_used = sorted({a for v in _af.loc[_af["Analysis set"] != "not used", "Accession"] for a in __import__("re").findall(r"GSE\d+", v)})
add("k21.search.recall_used_geo", f"{len(set(_used) & set(_h.accession))} of {len(_used)}", "search_hits.tsv; Additional file draft 9", "GEO series behind panels used in the analyses or the atlas (analysis set other than 'not used') that the search terms returned; the 26 of k19.search.recall_registry_geo add two series of panels not used and leave out GSE197285")
_s = json.load(open(HERE / "p20_sex.json")); _pc = lambda x: f"{100 * x:.1f}%"
add("p20.groups", f"{_s['women']} women, {_s['men']} men (of {_s['n_participants']}); {_s['n_per_group']} per group", "p20_sex.json", "DiOGenes, baseline to end of diet; sex from expression (XIST against Y-linked genes), which agrees with the last digit of the participant ID in all 211; the deposit records no sex, age, BMI or weight")
for _k, _lab in (("S1_w_to_m", "genes changed in women (FDR < 0.05), same direction in men"), ("S1_m_to_w", "genes changed in men (FDR < 0.05), same direction in women")):
    _v = _s[_k]; add(f"p20.{_k}", f"{_pc(_v['median'])} ({_pc(_v['lo'])} to {_pc(min(_v['hi'], 1))}); reference {_pc(_v['reference_median'])} ({_pc(_v['reference_p2.5'])} to {_pc(_v['reference_p97.5'])})", "p20_sex.json",
                     f"{_lab}; median of {_s['draws']} size-matched draws, interval from {_s['resamples']} participant resamples, upper bound capped at 100%; reference = two random sex-mixed groups of {_s['n_per_group']}, median and central 95% of {_s['draws']} draws")
_v = _s["S2_rho"]; add("p20.S2_rho", f"{_v['median']:.2f} ({_v['lo']:.2f} to {_v['hi']:.2f}); reference {_v['reference_median']:.2f} ({_v['reference_p2.5']:.2f} to {_v['reference_p97.5']:.2f})", "p20_sex.json", f"Spearman correlation of standardized change over {_s['universe_genes']} genes, women against men, groups of {_s['n_per_group']}")
_v = _s["S3"]; add("p20.S3", f"{_v['genes_fdr05']} genes at FDR < 0.05 ({', '.join(_v['genes'])}), {_v['opposite_sign_among_fdr05']} with opposite sign; {_v['genes_p05']} at P < 0.05 against {_v['expected_p05_by_chance']} expected", "p20_sex.json; p20_sex_genes.tsv", f"Welch test of the within-person change, all {_s['women']} women against all {_s['men']} men, BH over {_s['universe_genes']} genes")
_p = json.load(open(HERE / "p21_gse65540.json")); _A = _p["A"]; _B = _p["B"]
for _g in ("FASN", "ACACA", "ACLY", "ELOVL6", "SCD", "LEP"):
    add(f"p21.A.{_g}", f"d {_A[_g]['estimate']:+.2f} ({_A[_g]['lo']:+.2f} to {_A[_g]['hi']:+.2f}); mean log2 change {_A[_g]['mean_log2_change']:+.2f}", "p21_gse65540.json", f"GSE65540 (Poitou 2015), adipose, 3 months after bariatric surgery, n {_p['n']}; interval from {_p['resamples']} participant resamples" + ("; descriptive" if _g in ("SCD", "LEP") else ""))
add("p20.seeds", "20261229 (draws), 20261230 (reference draws), 20261231 (participant resamples)", "p20_sex.py; p20_sex.json", "seed base 20261209 + 20, + 21, + 22")
add("p21.seed", "20261239 (2,000 participant resamples)", "p21_gse65540.py; p21_gse65540.json", "seed base 20261209 + 30")
add("p21.A.mean_log2_four_enzymes", f"{_A['mean_log2_change_four_enzymes']:+.2f}", "p21_gse65540.json", "mean log2 change of FASN, ACACA, ACLY and ELOVL6 over the 22 participants (K22; point value, no interval computed)")
_m = _A["mean_d_four_enzymes"]; add("p21.A.mean_d_four_enzymes", f"{_m['estimate']:+.2f} ({_m['lo']:+.2f} to {_m['hi']:+.2f}); reading: {_A['reading']}", "p21_gse65540.json", "mean d of FASN, ACACA, ACLY and ELOVL6; the reading follows the rule logged before the download; the percentile interval gives the same reading")
add("p21.B.respiratory_chain", f"{_B['mean']:+.3f} ({_B['lo']:+.3f} to {_B['hi']:+.3f}); P {_B['p']:.2f}; {_B['genes_measured']} of {_B['genes_in_set']} genes measured; reading: {_B['reading']}", "p21_gse65540.json", "Reactome Respiratory Electron Transport genes, mean log2 change relative to all genes, per participant (the P19 statistic), n 22")
_ra = pd.read_csv(HERE.parent / "03_ledger" / "REGISTRY_added.tsv", sep="\t")
if _reg["meta"]["comparisons"] == 56:
    add("k21.atlas.counts", f"{_reg['meta']['comparisons']} comparisons from {_reg['meta']['panels']} panels; {len(_pubs)} publications", "06_atlas/site/data/registry.json", "the atlas as built with the six series of D61 (five publications); replaces k20.atlas.counts for the atlas text; the analyzed registry stays 49 / 40 / 38")
    add("k21.atlas_example.SCD", f"{len(_f7)} comparisons in {_f7.panel.nunique()} panels; {int((_f7.q < 0.05).sum())} at FDR < 0.05", "05_figures/data/fig7b.tsv", "atlas query for SCD, transcriptome layer, with the six added series; replaces k20.atlas_example.SCD")
for _r in _ra.itertuples():
    add(f"k21.added.{_r.panel.split(' ')[0]}", f"n {_r.n}; {_r.features} features; {_r.changed_fdr05} at FDR < 0.05", "REGISTRY_added.tsv", f"{_r.panel}, {_r.tissue}, {_r.layer}; atlas only")

# C43: two numbers the text quotes without a row
_v = pd.read_csv(HERE / "panels" / "gse77962_adipose.samples.tsv", sep="\t"); _v["subject"] = _v.title.str.extract(r"subject (\d+)$")[0].astype(int)
assert _v[_v.all3].groupby("subject")["height (cm)"].nunique().max() == 1  # weights follow the deposit's subject label (the arrays of 25 and 26 were exchanged, not their records)
_v = _v[_v.all3].pivot_table(index="subject", columns="visit", values="weight (kg)")
_dv = (_v.weight_stable - _v.end_wl).dropna()
add("c43.vink.stable_weeks_weight_change", f"{_dv.mean():+.2f} kg (SD {_dv.std(ddof=1):.2f}); n {len(_dv)}", "panels/gse77962_adipose.samples.tsv",
    "Vink et al.: weight at the stable-weight visit minus weight at the end of the diet, the 46 participants with all three visits; from the deposit's sample table, by the deposit's subject label")
_p18 = json.load(open(HERE / "p18_build.json")); _n68 = sum(_p18["baseline_to_end"].values()) + sum(_p18["baseline_to_end_control"].values())
add("c43.schutte.analyzed_of_randomized", f"{_n68} of 110", "p18_build.json; Schutte 2022 (PMID 35102369) full text",
    "Schutte et al.: participants with adipose arrays that passed the identity check (50 on the diets, 18 controls) over the 110 randomized (40 + 40 + 30); the 110 is read from the paper, not computed")

_k29 = pd.read_csv(HERE / "k29_denominator.tsv", sep="\t").set_index(["cohort", "statistic"])
for _c, _lab in (("gse141221_adipose", "DiOGenes"), ("gse77962_adipose", "Vink et al."), ("gse199063_adipose", "Kerr et al., 2 against 5 years")):
    _z = _k29.loc[(_c, "z")]; _d = _k29.loc[(_c, "den")]; _k = _k29.loc[(_c, "k")]
    add(f"k29.den.{_c}.z", f"{_z['median']:.1f} ({_z['p2.5']:.1f} to {_z['p97.5']:.1f}); minimum {_z['min']:.1f}; n {int(_z['n'])}", "k29_denominator.tsv (k29_denominator.py)",
        f"{_lab}: signed denominator of the later-to-first ratio (summed first-visit change in half B over genes selected and signed in half A) divided by its standard error; median, 2.5 to 97.5 percentile and minimum over the 200 splits; the minimum depends on the random seed (verify_k32), so quote the median")
    add(f"k29.den.{_c}.genes", f"{_k['median']:.0f} ({_k['p2.5']:.0f} to {_k['p97.5']:.0f})", "k29_denominator.tsv (k29_denominator.py)",
        f"{_lab}: number of genes selected in half A (FDR < 0.05) that enter the ratio; median and 2.5 to 97.5 percentile over the 200 splits")

_k31 = json.load(open(HERE / "k31_myeloid.json"))
for _c, _lab in (("diogenes_without_third_visit", "104 DiOGenes participants without a third visit"), ("vink_all", "Vink et al., all 48 participants"), ("diogenes_all", "DiOGenes, all 211 participants")):
    _m = _k31[_c]
    add(f"k31.myeloid.{_c}", f"{_m['rose_during_diet']} of {_m['genes']} rose during the diet ({_m['rose_fdr05_within_set']} at FDR < 0.05 within the set, {_m['fell_fdr05_within_set']} fell); median {_m['median_log2_change']:+.2f} log2 units; n {_m['n']}",
        "k31_myeloid.json (k31_myeloid.py)", f"the 83 Reactome neutrophil-degranulation genes among the 747 genes that fell after the diet (p17): sign of the mean end-of-diet change; {_lab}")

_x9 = pd.read_excel(HERE.parents[2] / "data" / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table9", header=None).astype(str)
_t9 = " ".join(_x9.to_numpy().ravel()); assert "presurgical weight from exam 2 to exam 4" in _t9 and "(125)" in _t9 and "(108)" in _t9
add("k32.yousri.regain", "108 of 233 regained at least 10% of their presurgical weight between exam 2 (2 years) and exam 4 (12 years); 125 did not", "yousri_tables_s003.xlsx, Supplementary_Table9 (title and group sizes)",
    "source cohort, surgery participants with regain data; not the 204 of the paired protein tests; regain is a percentage of presurgical weight, not of weight lost")

pref = [l.strip() for l in open(vf, encoding="utf-8") if l.strip() and not l.startswith("#")] if vf.exists() else []
for r in rows:
    if any(r["key"].startswith(p) for p in pref):
        r["status"] = "V"
out = HERE.parent / "03_ledger" / "NUMBERS.tsv"
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
print(len(rows), "rows ->", out)
