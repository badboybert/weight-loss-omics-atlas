#!/usr/bin/env python
"""Revision R1, K18 (C25 section 2): chance share of features with one direction in all k cohorts, prod(p_k) + prod(1 - p_k),
p_k = share of features that rose in cohort k, over the features measured in all k (same sets as P5 in build_atlas.py).
Also a permutation check (features shuffled within cohort) and, for the methylome, the same with the cohort median removed."""
import json, numpy as np, pandas as pd
from replib import HERE
AT = HERE / "atlas"
G = {"adipose_diet_4": ["adipose_table__baseline_to_end", "gse141221_adipose_table__baseline_to_end", "gse43471_adipose_table__baseline_to_end", "gse77962_adipose_diet_table__baseline_to_end"],
     "blood_methylome_3": ["directplus__baseline_to_post", "central_emtab8956__baseline_to_post", "drift2__baseline_to_post"]}
out = {}; rng = np.random.default_rng(20261211)
for lab, fs in G.items():
    T = [pd.read_parquet(AT / f"{f}.parquet", columns=["feature", "d"]).set_index("feature").d for f in fs]
    sh = T[0].index
    for t in T[1:]: sh = sh.intersection(t.index)
    d = np.column_stack([t.loc[sh].to_numpy(float) for t in T]); d = d[np.isfinite(d).all(axis=1)]
    def summ(d):
        s = np.sign(d); obs = float(((s > 0).all(axis=1) | (s < 0).all(axis=1)).mean()); p = (s > 0).mean(axis=0); z = (s == 0).mean(axis=0)
        ch = float(np.prod(p) + np.prod(1 - p - z))
        perm = []
        for _ in range(200):
            sp = np.column_stack([rng.permutation(s[:, j]) for j in range(s.shape[1])]); perm.append(((sp > 0).all(axis=1) | (sp < 0).all(axis=1)).mean())
        return dict(features=int(len(d)), share_rose_per_cohort=[round(float(x), 4) for x in p], observed_all_one_direction=round(obs, 4), chance_product_rule=round(ch, 4),
                    chance_by_permutation_mean=round(float(np.mean(perm)), 4), chance_if_half=round(2 * 0.5 ** d.shape[1], 4), observed_all_up=round(float((s > 0).all(axis=1).mean()), 4), observed_all_down=round(float((s < 0).all(axis=1).mean()), 4),
                    chance_all_up=round(float(np.prod(p)), 4), chance_all_down=round(float(np.prod(1 - p - z)), 4))
    out[lab] = dict(cohorts=fs, as_is=summ(d), cohort_median_removed=summ(d - np.median(d, axis=0)))
json.dump(out, open(HERE / "k18_chance.json", "w"), indent=1); print(json.dumps(out, indent=1))
