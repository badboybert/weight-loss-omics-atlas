#!/usr/bin/env python3
"""Revision R1, rows asked for in C14 (K09). Output: k09_rows.json.
(5d) metabolome: By-Band-Sleeve (Metabolon, serum) against Bagheri (Metabolon, plasma), metabolites matched by exact
     lower-cased name; discovery = FDR < 0.05 in the first-named cohort; chance = fa*fb + (1-fa)(1-fb) as in replib.agree.
(5b) SCD in the atlas: comparisons and panels returned for the transcriptome layer.
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE

A = HERE / "atlas"; out = {}
ld = lambda k: pd.read_parquet(A / f"{k}__baseline_to_post.parquet").assign(key=lambda t: t.feature.astype(str).str.lower().str.strip()).drop_duplicates("key").set_index("key")
b, g = ld("bbs_metabolon"), ld("bagheri"); sh = b.index.intersection(g.index)
def agree(x, y):
    d = x.loc[sh]; r = y.loc[sh]; k = d.q < 0.05; fa = (d.effect[k] > 0).mean(); fb = (r.effect > 0).mean()
    same = (np.sign(d.effect[k]) == np.sign(r.effect[k]))
    return {"discovery_fdr05": int(k.sum()), "same_direction": float(same.mean()), "chance": float(fa * fb + (1 - fa) * (1 - fb)),
            "same_direction_and_fdr05": float((same & (r.q[k] < 0.05)).mean()), "rho_effect_over_se": float(stats.spearmanr(d.effect / d.se, r.effect / r.se)[0])}
out["metabolome"] = {"shared": len(sh), "bbs_features": len(b), "bagheri_features": len(g), "bbs_changed": int((b.q < 0.05).sum()), "bagheri_changed": int((g.q < 0.05).sum()),
                     "bbs->bagheri": agree(b, g), "bagheri->bbs": agree(g, b)}
rg = pd.read_csv(HERE.parent / "03_ledger" / "REGISTRY.tsv", sep="\t"); rows = []
for _, r in rg[rg.layer == "transcriptome"].iterrows():
    t = pd.read_parquet(A / r.atlas_file); h = t[t.feature == "SCD"]
    if len(h):
        rows.append({"panel": r.panel, "comparison": r.comparison, "tissue": r.tissue, "effect": float(h.effect.iloc[0]), "q": float(h.q.iloc[0]), "n": int(h.n.iloc[0])})
s = pd.DataFrame(rows); s.to_csv(HERE / "k09_scd_example.tsv", sep="\t", index=False)
out["scd"] = {"comparisons": len(s), "panels": int(s.panel.nunique()), "transcriptome_comparisons": int((rg.layer == "transcriptome").sum()), "transcriptome_panels": int(rg[rg.layer == "transcriptome"].panel.nunique()),
              "fell": int((s.effect < 0).sum()), "fell_fdr05": int(((s.effect < 0) & (s.q < 0.05)).sum()), "rose_fdr05": int(((s.effect > 0) & (s.q < 0.05)).sum()),
              "adipose_comparisons": int(s.tissue.str.contains("adipose").sum()), "adipose_fell_fdr05": int((s.tissue.str.contains("adipose") & (s.effect < 0) & (s.q < 0.05)).sum())}
# P5 counts with the paper's definition of "changed": BH FDR < 0.05 INSIDE the genes measured in all four diet cohorts
# (the p5 row takes BH over each array's full gene list; checker K09 must-fix 1).
from replib import bh
P4 = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose"]
E = {p: pd.read_csv(HERE / "effects" / f"{p}__baseline_to_end.tsv", sep="\t").set_index("gene") for p in P4}
u = E[P4[0]].index
for p in P4[1:]:
    u = u.intersection(E[p].index)
S = pd.DataFrame({p: np.where(bh(E[p].loc[u].p.to_numpy(float)) < 0.05, np.sign(E[p].loc[u].mean_change), 0) for p in P4}, index=u)
out["p5_in_universe"] = {"genes": len(u), "changed_in_at_least_one": int((S != 0).any(axis=1).sum()), "opposite_in_two": int(((S == 1).any(axis=1) & (S == -1).any(axis=1)).sum())}
json.dump(out, open(HERE / "k09_rows.json", "w"), indent=1); print(json.dumps(out, indent=1)); print(s.round(3).to_string())
