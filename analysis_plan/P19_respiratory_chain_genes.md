# P19 respiratory chain genes

**When logged.** Logged on 2026-12-11. File times do NOT show that the rule was logged before the analysis ran: the log entry and the result files carry the same modification time. The order rests on the session record only.

**Stated departures.**
- The independent check added a comparison with expression-matched random gene sets, which the rule did not name; the text does not quote it.

---

The entry as logged (revision_R1/03_ledger/DECISIONS.md, lines 1034 to 1048), word for word:

## 2026-12-11 — P19 pre-specification (logged before any P19 number is computed)
Question (from van der Kolk 2021, PMID 33560372): do oxidative-phosphorylation genes fall after diet and rise after
bypass in our adipose panels, and does that separate diet from bypass once the diet has ended?
Gene set: primary = Reactome "Respiratory Electron Transport" (04_analysis/gene_sets/Reactome_Pathways_2024.gmt);
sensitivity = GO "Oxidative Phosphorylation (GO:0006119)". Genes measured in the panel; no selection by effect.
Statistic, per comparison: for each participant, the mean log2 change over the set's genes minus the mean log2 change
over all measured genes; report its mean, the mean divided by its SD across participants (standardized), a 95%
interval from the t distribution over participants, and the share of set genes whose mean change is positive.
Sensitivity: the same without subtracting the all-gene mean.
Comparisons: DiOGenes (end of diet; later visit; end to later), Vink (end of diet; stable weight; end to stable),
Van Bussel, Campbell, Schutte diet arms and controls, Kerr bypass (2 years; 5 years; 2 to 5 years).
Reading fixed in advance: "same as van der Kolk" = negative at end of diet with an interval excluding 0 in DiOGenes and
Vink, AND positive at 2 years after bypass with an interval excluding 0. Whatever the result, it is reported beside the
lipogenic exception; the convergence correlations (rho with bypass) are not recomputed. One R check, then stop.
