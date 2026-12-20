#!/usr/bin/env python3
"""Revision R1, P17: pathway enrichment of the shared undone component (pre-specified in DECISIONS, "addition P17").
Input genes: FDR < 0.05 for the change between the end of the diet and the later visit in BOTH three-visit
cohorts (GSE141221 n = 107, GSE77962 n = 46), same direction; split by direction.
Universe U12: genes measured in both cohorts; BH for the gene-level FDR is taken inside U12.
Method (the P13 method): over-representation (hypergeometric, upper tail) on GO Biological Process and Reactome,
terms with 15-500 genes inside U12, BH FDR < 0.05 across the terms tested, per library and direction.
Gene sets: Enrichr libraries fetched once through gseapy and stored in gene_sets/ with their version names.
Output: p17_input_genes.tsv, p17_enrichment.tsv, p17.meta.json
"""
import json
import numpy as np, pandas as pd
from replib import HERE, load_diff, panel_stats
from ora import ora

A = load_diff("gse141221_adipose", "end_to_stable"); B = load_diff("gse77962_adipose", "end_to_stable")
U = sorted(set(A.index) & set(B.index))
da, _, qa = panel_stats(A.loc[U].to_numpy(float)); db, _, qb = panel_stats(B.loc[U].to_numpy(float))
g = pd.DataFrame({"gene": U, "d_gse141221": da, "q_gse141221": qa, "d_gse77962": db, "q_gse77962": qb})
both = (g.q_gse141221 < 0.05) & (g.q_gse77962 < 0.05)
g["set"] = np.where(both & (da > 0) & (db > 0), "up_after_diet", np.where(both & (da < 0) & (db < 0), "down_after_diet",
                    np.where(both, "opposite", "")))
g[g.set != ""].to_csv(HERE / "p17_input_genes.tsv", sep="\t", index=False)
meta = {"universe_U12": len(U), "n_sig_both": int(both.sum()),
        "input": g.set.value_counts().drop("", errors="ignore").to_dict(), "libraries": {}}
t, meta["libraries"] = ora(U, {d: set(g.gene[g.set == d]) for d in ("up_after_diet", "down_after_diet")})
t.to_csv(HERE / "p17_enrichment.tsv", sep="\t", index=False)
meta["terms_fdr05"] = {f"{a}|{b}": int(n) for (a, b), n in t[t.fdr < 0.05].groupby(["library", "direction"]).size().items()}
json.dump(meta, open(HERE / "p17.meta.json", "w"), indent=1)
print(json.dumps(meta, indent=1))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
for (a, b), x in t[t.fdr < 0.05].groupby(["library", "direction"]):
    print("\n==", a, b, len(x)); print(x.head(15)[["term", "term_genes_in_U12", "overlap", "fold", "fdr"]].to_string(index=False))
