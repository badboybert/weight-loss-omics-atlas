#!/usr/bin/env python3
"""P19 (D59): oxidative-phosphorylation genes after diet and after bypass, per participant. Pre-specified in DECISIONS.md."""
import json, sys
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, load_diff
def gset(f, name):
    for ln in open(HERE / "gene_sets" / f, encoding="utf-8"):
        p = ln.rstrip("\n").split("\t")
        if p[0] == name: return sorted({g for g in p[2:] if g})
    raise KeyError(name)
SETS = {"reactome_ret": gset("Reactome_Pathways_2024.gmt", "Respiratory Electron Transport"), "go_oxphos": gset("GO_Biological_Process_2025.gmt", "Oxidative Phosphorylation (GO:0006119)")}
CMP = [("DiOGenes", "end of diet", "gse141221_adipose", "baseline_to_end"), ("DiOGenes", "later visit", "gse141221_adipose", "baseline_to_stable"), ("DiOGenes", "end of diet to later visit", "gse141221_adipose", "end_to_stable"),
       ("Vink", "end of diet", "gse77962_adipose", "baseline_to_end"), ("Vink", "stable weight", "gse77962_adipose", "baseline_to_stable"), ("Vink", "end of diet to stable weight", "gse77962_adipose", "end_to_stable"),
       ("Van Bussel", "end of diet", "gse84046_adipose", "baseline_to_end"), ("Campbell", "month 6", "gse43471_adipose", "baseline_to_end"),
       ("Schutte", "end of diet, diet arms", "gse197285_adipose", "baseline_to_end"), ("Schutte", "controls", "gse197285_adipose", "baseline_to_end_control"),
       ("Kerr", "2 years after bypass", "gse199063_adipose", "baseline_to_end"), ("Kerr", "5 years after bypass", "gse199063_adipose", "baseline_to_year5"), ("Kerr", "2 to 5 years", "gse199063_adipose", "year2_to_year5")]
rows = []
for coh, lab, panel, con in CMP:
    D = load_diff(panel, con); D = D[np.isfinite(D).all(axis=1)]; allm = D.mean(axis=0)
    for sn, genes in SETS.items():
        S = D.loc[D.index.intersection(genes)]
        for centred in (True, False):
            sc = (S.mean(axis=0) - allm) if centred else S.mean(axis=0); n = len(sc); m = float(sc.mean()); sd = float(sc.std(ddof=1)); h = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
            gm = S.mean(axis=1) - (float(D.to_numpy().mean()) if centred else 0.0)
            rows.append(dict(cohort=coh, comparison=lab, panel=panel, contrast=con, gene_set=sn, centred=centred, n=n, genes_in_set=len(genes), genes_measured=len(S), mean=m, lo=m - h, hi=m + h,
                             standardized=m / sd, p=float(stats.ttest_1samp(sc, 0).pvalue), share_genes_up=float((gm > 0).mean())))
t = pd.DataFrame(rows); t.to_csv(HERE / "p19_oxphos.tsv", sep="\t", index=False, lineterminator="\n")
json.dump({"sets": {k: len(v) for k, v in SETS.items()}, "rows": len(t)}, open(HERE / "p19_oxphos.json", "w"))
sys.stdout.reconfigure(encoding="ascii", errors="replace")
print(t[(t.gene_set == "reactome_ret") & t.centred][["cohort", "comparison", "n", "genes_measured", "mean", "lo", "hi", "standardized", "p", "share_genes_up"]].round(3).to_string(index=False))
print(t[(t.gene_set == "go_oxphos") & t.centred][["cohort", "comparison", "genes_measured", "mean", "lo", "hi", "share_genes_up"]].round(3).to_string(index=False))
print(t[(t.gene_set == "reactome_ret") & ~t.centred][["cohort", "comparison", "mean", "lo", "hi"]].round(3).to_string(index=False))
