# P21 — lipogenic and respiratory-chain readouts in GSE65540

Logged 2026-12-11 14:46 UTC, before the series was downloaded.

## 7. On hold for the author: C29 section 3, extended (P21)

Run this only after a separate message from the author confirms it, and only if the editor grants the extension. If confirmed, log and commit the rule below before any of the held values is read, then run it. The text will call GSE65540 a separate cohort.

**Known so far.** The PubMed abstract of Poitou 2015 (PMID 25938420):
- 22 women;
- adipose RNA-seq before and three months after bariatric surgery;
- genes that fell after surgery were enriched for metabolic functions of adipose tissue.

So the lipogenic readout is not blind; the respiratory-chain readout is.

**Readout A, lipogenic enzymes.** This is C29 section 3 as written. Report d with its 95% interval (2,000 participant resamples) for FASN, ACACA, ACLY and ELOVL6; SCD and LEP are descriptive. The reading uses the mean d of the four enzymes:
- "lower, as at the end of the diets" if it is below zero with its interval below zero;
- "raised, as at two and five years after bypass" if it is above zero with its interval above zero;
- otherwise "unclear".

**Readout B, respiratory-chain genes.** Use the P19 statistic and its second gene set. Per participant, it is the mean log2 change of the Reactome "Respiratory electron transport" genes minus the mean log2 change of all measured genes, with a 95% interval from the t distribution. The reading:
- "lower, as after the diets" if the mean is below zero with its interval below zero;
- "raised, as after bypass" if it is above zero with its interval above zero;
- otherwise "unclear".

**Commitment.** Both readouts are reported whatever they show, in three places:
- one or two sentences in Results section 2;
- an Additional-file table;
- the response to R3.4.
