#!/usr/bin/env python3
"""P18, for the Additional-file panel (C27 item 1): intervals for each diet arm, same method as p18_step2.py
(2,000 resamples of participants within the arm; estimate +/- 1.96 bootstrap SD). No new test."""
import json
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff
core = pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t").set_index("gene"); D = load_diff("gse197285_adipose", "baseline_to_end")
arm = pd.read_csv(HERE / "effects" / "gse197285_adipose__baseline_to_end.pairs.tsv", sep="\t").set_index("participant").arm.loc[D.columns]
cg = [g for g in core.index if g in D.index]; s = np.where(core.loc[cg, "direction"] == "up", 1, -1); Dc = D.loc[cg].to_numpy(float)
share = lambda M: float((np.sign(M.mean(axis=1)) == s).mean()); rng = np.random.default_rng(SEED + 181); out = {}
for a in sorted(arm.unique()):
    M = Dc[:, (arm == a).to_numpy()]; n = M.shape[1]; dr = np.array([share(M[:, rng.integers(0, n, n)]) for _ in range(2000)]); e = share(M); sd = dr.std(ddof=1)
    out[a] = {"n": n, "estimate": e, "lo": e - 1.96 * sd, "hi": e + 1.96 * sd, "pct_lo": float(np.percentile(dr, 2.5)), "pct_hi": float(np.percentile(dr, 97.5))}
j2 = json.load(open(HERE / "p18_step2.json")); assert all(abs(out[a]["estimate"] - j2[f"T1_arm_{a}"]["share"]) < 1e-12 for a in out) and len(cg) == 525
json.dump(out, open(HERE / "p18_arms.json", "w"), indent=1); print(json.dumps(out))
