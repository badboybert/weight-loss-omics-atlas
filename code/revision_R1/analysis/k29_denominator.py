#!/usr/bin/env python3
"""Revision R1, K29 check 3a: is the signed denominator of each split-half ratio far from zero?
Diagnostic only; no reported number changes. Same seeds and split order as p7_stable.py and p8_durability.py, so the
ratio medians must reproduce the ledger. Per split: den = sum over A's FDR<0.05 genes of sign_A x mean change in B
(end of diet, or 2 years); se = SD over B's participants of their per-person signed sum / sqrt(n_B) (selection held);
z = den / se. Output: k29_denominator.tsv."""
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff, panel_stats
S = 200; uni = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist(); out = []


def run(name, num, den, rng, extra=None):
    n = den.shape[1]; acc = []
    for _ in range(S):
        perm = rng.permutation(n)
        if extra: rng.permutation(extra)  # p8 draws a control permutation per split
        a, b = perm[: n // 2], perm[n // 2:]
        da, _, qa = panel_stats(den[:, a]); disc = qa < 0.05; sg = np.sign(da[disc])
        per = (sg[:, None] * den[:, b][disc]).sum(axis=0); d = per.mean(); se = per.std(ddof=1) / np.sqrt(len(b))
        acc.append({"den": d, "z": d / se, "ratio": (sg * num[:, b].mean(axis=1)[disc]).sum() / d, "k": int(disc.sum()), "den_per_gene": d / disc.sum()})
    acc = pd.DataFrame(acc)
    for c in acc:
        q = np.percentile(acc[c], [50, 2.5, 97.5, 0])
        out.append({"cohort": name, "n": n, "statistic": c, "median": q[0], "p2.5": q[1], "p97.5": q[2], "min": q[3]})


rng = np.random.default_rng(SEED + 7)
for p in ("gse141221_adipose", "gse77962_adipose"):
    E, St = (load_diff(p, c).loc[uni].to_numpy(float) for c in ("baseline_to_end_all3", "baseline_to_stable"))
    run(p, St, E, rng)
P = "gse199063_adipose"; D2, D5, DL = load_diff(P, "baseline_to_end"), load_diff(P, "baseline_to_year5"), load_diff(P, "year2_to_year5")
ids = [c for c in D5.columns if c in set(D2.columns) & set(DL.columns)]
nc = int((pd.read_csv(HERE / "panels" / f"{P}.samples.tsv", sep="\t").visit == "control").sum())
run(P, D5.loc[uni, ids].to_numpy(float), D2.loc[uni, ids].to_numpy(float), np.random.default_rng(SEED + 8), extra=nc)
o = pd.DataFrame(out); o.to_csv(HERE / "k29_denominator.tsv", sep="\t", index=False)
pd.set_option("display.width", 200); print(o.round(3).to_string(index=False))
