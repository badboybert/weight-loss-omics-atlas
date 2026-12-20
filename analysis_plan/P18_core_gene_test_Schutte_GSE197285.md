# P18 core gene test Schutte GSE197285

**When logged.** Logged on 2026-12-11 before the series was downloaded (order recorded in the log, not by a commit).

**Stated departures.**
- The identity rule was replaced after the screen and before the test; four participants were left out by it, and including them changes nothing (decisions log, "P18 result and check").
- LEP is reported with the four enzymes as a descriptive value.

---

The entry as logged (revision_R1/03_ledger/DECISIONS.md, lines 935 to 977), word for word:

### Analysis plan log, addition P18: GSE197285 test — pre-specification (D49)
Logged 2026-12-11 BEFORE the series matrix was downloaded. Known so far: GEO metadata only (288 samples; "144 before,
144 after" by sample labels) and the PubMed abstract of Schutte 2022 (PMID 35102369): 12-week 25 % energy
restriction, high- and low-nutrient-quality arms (n = 40 each), habitual-diet control arm (n = 30).
Question. Do the 584 core genes, fixed on 2026-12-10 from four diet cohorts, change in the same direction in a
cohort of other participants found by the dated search of 2026-12-11?
Preparation. Same rules as the other adipose panels: one probe per gene by highest mean expression, pairs by
participant, change = after minus before, standardized change d = mean / SD of within-person change. Identity
screen as for the other panels; pairs that fail are left out and counted. Arms from the deposit. Phase of the
after sample (in energy restriction or weight stable) read from the paper and carried as an attribute.
T1 (primary). Among core genes measured, the share whose d in the pooled energy-restriction arms has the core's
  sign. Interval: 2,000 resamples of participants. Outcome rule: "replicates in direction" if the lower 95 % bound
  is above 0.50; "does not replicate" if the interval includes 0.50. Context (not a pass rule): the same share when
  each of the four cohorts is left out of the definition and tested (computed from existing panels, script first).
T2 (control arm). The same share in the habitual-diet arm, and for the between-arm contrast (mean change in the
  energy-restriction arms minus mean change in control, Welch t). Prediction: the control share's interval includes
  0.50 or lies well below the diet share; the contrast share's lower bound is above 0.50. If the control arm moves
  the core as much as the diet arms, that is reported as evidence against a diet-specific core.
T3 (energy-deficit proposal). Spearman correlation, over the P12 universe measured here, of d in the pooled
  energy-restriction arms with the bypass 2-year response (full panel). Prediction logged now: within the range
  of the four end-of-diet cohorts (0.13 to 0.35) and, for a 25 % restriction, nearer Van Bussel and Campbell
  (0.30 to 0.35) than the very-low-calorie values (0.10 to 0.17). Reported with its participant-resampling
  interval and where it falls; a value below 0.17 is reported as against the proposal.
T4 (sensitivity, Additional file). The core re-derived from five cohorts with the same rule scaled (same sign at
  FDR < 0.05 in at least 4 of 5, none opposite): its size and overlap with the 584.
Descriptive. The two diet arms separately for T1; the five lipogenic enzymes and SCD (sign, FDR).
Commitment. Every outcome above is reported, in one Results paragraph and one Additional-file panel. The cohort
enters Table 1 / the Additional file and the atlas labelled "identified by the dated search; validation only".
P18 addendum, logged after reading the sample metadata and BEFORE any expression value was read: the deposit has
72 participants with four arrays each (before/after x fasted/4 h after a mixed meal): 27 + 27 in the two
energy-restriction arms and 18 on the habitual diet. Only the FASTED arrays are used (all other adipose panels are
fasting biopsies); the postprandial arrays are not analysed. So the test has up to 54 diet pairs and 18 control
pairs, not the "about 72" estimated from labels. Platform GPL17692 (Human Gene 2.1 ST).
P18 identity rule, logged BEFORE any test statistic (2026-12-11). Expression sex matches the label in all 72
participants and all four arrays. The partner-match screens have low power on this array (median partner r 0.28
with fasted arrays only; 0.45 and 0.52 with all four arrays, top-variance genes and the fixed genotype-dependent
list; p18_identity.tsv, p18_identity2.tsv). Rule fixed now: a participant is left out when the partner is not the
best match under BOTH four-array methods (P003, P097, P100, P107). Sensitivities reported: all 72 participants,
and only participants ranked first under both methods.
P18 step 1 (context, no GSE197285 value read; p18_step1.json): with each cohort left out of the definition, the
share of the remaining-three core with the same sign in the left-out cohort is 0.97 (Van Bussel, 374 genes),
1.00 (DiOGenes, 106), 0.92 (Campbell, 303) and 1.00 (Vink, 113); with the 2-of-3 rule 0.90, 0.98, 0.84, 0.95.
