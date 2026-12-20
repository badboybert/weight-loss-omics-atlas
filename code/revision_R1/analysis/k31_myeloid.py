#!/usr/bin/env python3
"""K31 (author's exception to D56, 16 Dec 2026): did the 83 neutrophil-degranulation genes among the 747 genes that fell
after the diet (p17) rise during the diet? Same design as c13b.opposition_independent: sign of the mean end-of-diet change,
(i) in the 104 DiOGenes participants without a third visit (independent of the genes' definition), (ii) Vink et al., all,
(iii) DiOGenes, all. Reported whatever it shows. Output: k31_myeloid.json"""
import json
import numpy as np, pandas as pd
from replib import HERE, load_diff, panel_stats
t = pd.read_csv(HERE / "p17_enrichment.tsv", sep="\t")
r = t[(t.library.str.contains("Reactome")) & (t.direction == "down_after_diet") & t.term.str.contains("Neutrophil Degranulation")]
assert len(r) == 1 and int(r.overlap.iloc[0]) == 83, r
genes = r.genes.iloc[0].split(";"); assert len(genes) == 83 == len(set(genes))
inp = pd.read_csv(HERE / "p17_input_genes.tsv", sep="\t"); down = set(inp.gene[inp.set == "down_after_diet"]); assert len(down) == 747 and set(genes) <= down
E = {p: load_diff(p, "baseline_to_end") for p in ("gse141221_adipose", "gse77962_adipose")}
E3 = load_diff("gse141221_adipose", "baseline_to_end_all3")
rest = E["gse141221_adipose"].drop(columns=[c for c in E3.columns if c in E["gse141221_adipose"].columns]); assert rest.shape[1] == 104
out = {}
for lab, D in (("diogenes_without_third_visit", rest), ("vink_all", E["gse77962_adipose"]), ("diogenes_all", E["gse141221_adipose"])):
    g = [x for x in genes if x in D.index]; d, _, q = panel_stats(D.loc[g].to_numpy(float)); m = D.loc[g].mean(axis=1).to_numpy()
    allm = D.loc[[x for x in down if x in D.index]].mean(axis=1)
    out[lab] = {"n": D.shape[1], "genes": len(g), "rose_during_diet": int((m > 0).sum()), "share": float((m > 0).mean()),
                "rose_fdr05_within_set": int(((q < 0.05) & (d > 0)).sum()), "fell_fdr05_within_set": int(((q < 0.05) & (d < 0)).sum()),
                "median_log2_change": float(np.median(m)), "all_747_share_rose": float((allm > 0).mean()), "all_747_measured": int(len(allm))}
json.dump(out, open(HERE / "k31_myeloid.json", "w"), indent=1); print(json.dumps(out, indent=1))
