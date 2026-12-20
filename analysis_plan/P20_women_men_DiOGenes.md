# P20 women men DiOGenes

**When logged.** Logged on 2026-12-11 14:46 UTC and committed to the repository before the analysis was run (commit 9e641ae 2026-12-11T22:46:20+08:00, branch revision-R1-analysis-plan, local).

**Stated departures.**
- The deposit records no sex, so expression sex was used, as the rule allows. It agrees with the last digit of the participant ID in all 211 participants, and no participant changes expression sex between visits.
- The smaller group is the 61 men, so n = 61 and the men enter every draw in full.
- Intervals: median over the 200 draws plus or minus 1.96 SD over 1000 resamples in which women and men are each resampled with replacement (n per group). The rule did not fix the number of resamples.
- The deposit has no age, BMI or weight per participant, so the descriptive table holds the counts by sex only.

---

The entry as logged (revision_R1/03_ledger/DECISIONS.md, lines 1108 to 1140), word for word:

### P20 — rule, word for word from C29 section 2 (where it is called P19 and D59)

## 2. Women and men in DiOGenes (D59): P19, logged before it runs

**Question.** Does the adipose response to the low-calorie diet differ between women and men? (R3.4: "Was sex and other demographics taken into account?")

**Data.**
- GSE141221, baseline to the end of the low-calorie diet: the 211 participants of the primary panel, after the identity exclusions.
- Sex is taken as recorded in the deposit. If the deposit has none, use expression sex (XIST and the Y genes, as in the identity screen), and say which. 7-040-1 keeps its recorded sex and is noted.

**Groups.**
- Let n be the size of the smaller sex group. In each of 200 draws, compare the smaller group in full with n participants drawn without replacement from the larger group.
- Reference, 200 draws: two disjoint groups of n participants drawn from all 211, regardless of sex.
- If n exceeds 105, every group in both comparisons has 105.

**Statistics.** Use the paper's own definitions and code, over the P12 universe of 11,475 genes.
- **S1. Agreement in direction.** Take the genes at FDR < 0.05 in one group (paired t-test, BH). S1 is the share of them whose mean change in the other group has the same sign. Compute it both ways (women to men, and men to women), each with its chance level from the two groups' shares of rising genes.
- **S2. Correlation.** The Spearman ρ of d between the two groups.
- **S3. Genes whose change differs by sex.** A Welch t-test of the within-person change, all women against all men, with BH. Report the count at FDR < 0.05, and name the genes if there are 30 or fewer.

**Intervals.** S1 and S2 are computed as for the other split estimates: medians over the 200 draws, with intervals from separate resampling of participants within each group. Log the seeds. For the reference, report the median and the 2.5th–97.5th percentiles over its 200 draws.

**Reading, fixed now.** There is no pass rule and no equivalence claim. S1 and S2 for women and men are reported beside the reference.
- If they lie within the reference range, the text says that women and men agreed as closely as two random groups of the same size.
- If they lie below it, the text says by how much, and S3 names the genes that differ.

**Descriptive.** The numbers of women and men, baseline age and BMI by sex, and weight change by sex where the deposit has it.

**Commitment.** The result is reported whatever it shows, in three places:
- one sentence in the response to R3.4;
- one paragraph in Supplementary Methods S1, beside the centering check;
- a pointer from the limitations sentence on baseline characteristics, which will name sex.
