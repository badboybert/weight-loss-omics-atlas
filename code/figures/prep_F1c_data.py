#!/usr/bin/env python
"""prep_F1c_data.py — Figure 1c source data: per-layer correlation between a mark's reversibility score
(Z_responsiveness) and log total sample size (n_total_pairs).

PEARSON r, exactly as the pipeline's own QC computes it (src/score_reversibility.py: np.corrcoef on finite
pairs, all marks). The values used to be typed into render_F1.R (-0.16/-0.28/-0.24/-0.02) and labelled
"Spearman"; the methylome value was also double-rounded (-0.23498 printed as -0.24). Found 2026-10-06.
Output: source_data/F1c_power_corr.csv (layer, r_pearson, n_marks)."""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SIG = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "source_data")
d = pd.read_csv(os.path.join(SIG, "results", "reversibility_score_all_layers.tsv"), sep="\t",
                usecols=["layer", "Z_responsiveness", "n_total_pairs"])
NAME = {"proteome": "proteome", "transcriptome": "transcriptome", "methylation": "methylome", "metabolome": "metabolome"}
rows = []
for layer, g in d.groupby("layer"):
    z = g["Z_responsiveness"].to_numpy(float); n = np.log(g["n_total_pairs"].to_numpy(float))
    m = np.isfinite(z) & np.isfinite(n)
    rows.append({"layer": NAME[layer], "r_pearson": np.corrcoef(z[m], n[m])[0, 1], "n_marks": int(m.sum())})
out = pd.DataFrame(rows).set_index("layer").loc[["proteome", "transcriptome", "methylome", "metabolome"]].reset_index()
assert len(out) == 4 and out.r_pearson.abs().lt(0.3).all()
out.to_csv(os.path.join(OUT, "F1c_power_corr.csv"), index=False)
print(out.to_string(index=False))
