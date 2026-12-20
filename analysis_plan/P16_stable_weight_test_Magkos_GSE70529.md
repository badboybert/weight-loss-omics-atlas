# P16 stable weight test Magkos GSE70529

**When logged.** Logged in the decisions log on 2026-12-10 before the test ran (order recorded in the log, not by a commit).

**Stated departures.**
- None in the test itself. An identity rule for one flagged pair was fixed after the reference draws and before the observed value was computed; the independent screen cleared the pair, so all nine pairs are the primary reading and eight are shown beside it (decisions log, "P16 STEP 1 result" and "P16 STEP 2 result").

---

The entry as logged (revision_R1/03_ledger/DECISIONS.md, lines 385 to 432), word for word:

### Analysis plan log, addition P16: GSE70529 test — pre-specification (D27)
Logged word for word from C08 section 3 on 2026-12-10, BEFORE any GSE70529 value or reference distribution was computed.
Code-side reading of one point, fixed now: 'report step 1 before step 2' = the step 1 result is written to this log by a script that does not compute rho_obs; rho_obs is computed by a second script run afterwards.
```
## 3. GSE70529 test — pre-specification (log verbatim before running)
Question. Does an independent diet cohort sampled at stable weight resemble the bypass response the way a
weight-stable visit does, or the way an end-of-diet visit does?
Data. GSE70529: abdominal subcutaneous adipose, individualised low-calorie diet, n = 9, baseline (A) vs 15 % target
(D; 16.4 % achieved), sampled after >= 3 weeks at < 2 % weight change, median 10.4 months. Arrays B and C (5 % and
10 % targets) are not used. Secondary set; descriptive.
Preparation. Rebuild at participant level with the same rules as the other adipose panels: gene-collapse rule,
identity screen (expression sex at both visits; person-specific autosomal genes), sign convention (D minus A).
Universe U = the P12 universe (11,475 genes) intersected with genes measured in GSE70529; report its size.
Observed statistic. rho_obs = Spearman correlation over U between GSE70529's signed response and GSE199063's
baseline-to-2-year response (full panel, n = 49).
Reference distributions (computed FIRST, before rho_obs). GSE77962 participants with all three visits (n = 46):
1,000 draws of 9 participants without replacement. In each draw, for the same 9 people, compute the end-of-diet
response and the weight-stable response, and the Spearman correlation of each with the same full bypass response
over U. This gives distribution E (end of diet) and distribution S (weight-stable).
Step 1. Report the medians and 2.5-97.5 percentiles of E and S and how much they overlap. If the 95th percentile
of E is above the 5th percentile of S, say so before step 2: the test then has limited power to separate the two
states at n = 9.
Step 2. Compute rho_obs and place it:
  - consistent with the weight-stable state: rho_obs above the 95th percentile of E and not below the 5th
    percentile of S;
  - consistent with the end-of-diet state: rho_obs below the 5th percentile of S and not above the 95th
    percentile of E;
  - between the two: above the 95th percentile of E and below the 5th percentile of S;
  - not separable: within both ranges.
Report rho_obs, its percentile in E and in S, and the outcome category. Full-size values (0.17 end of diet,
0.41 weight-stable) are context only.
Secondary, reported the same way: the bypass 5-year response in place of the 2-year response.
Caveats to carry as attributes, not to adjust for: GSE70529 is about 10 months after the start, GSE77962 4 weeks
after its diet; platforms differ (Human Gene 1.0 ST vs 1.1 ST vs Clariom D); GSE70529 sex mix from Table 1.
Where it goes. One sentence in Results section 2 and one Additional-file panel (E and S distributions with
rho_obs marked).
```

### Analysis plan log, addition P17: pathway enrichment of the shared undone component (C08 section 4)
```
Pathway enrichment of the shared undone component (P13 method: over-representation on GO BP and Reactome,
universe U12 = genes measured in both three-visit cohorts, term size 15-500, BH FDR < 0.05; input = genes with
FDR < 0.05 between the end of the diet and the later visit in both cohorts, same direction, split by direction).
Reason: Results section 2 currently names four fat-synthesis enzymes as the example of the undone part. An
enrichment result would say whether fat synthesis is the main theme of that part, or one theme among several.
```
P14 amendment (D22, C08 2b): downsampling sizes n = 9, 12 and 16 added to 22, 25, 48 and 49.
