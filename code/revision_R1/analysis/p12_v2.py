#!/usr/bin/env python3
"""Revision R1, P12 (+ P14 ceiling), second version after the independent check of 2026-12-09.

Changes from p12_replication.py: intervals with both cohorts resampled (replib.agree); no pass/fail rule, `chance`
reported instead; input fingerprint written with the output; rho also in each pair's own gene universe; a
sensitivity with GSE141221 changes median-centred per participant.
Ceiling: disjoint GSE141221 subsets at the two panels' sizes (110 where the panel is GSE141221), S draws.
Output: p12_v2.tsv, p12_v2.meta.json. Runs in a few minutes; re-run from scratch if interrupted.
"""
import json, sys
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff, agree, fingerprint

PANELS = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose"]
BIG = "gse141221_adipose"
B, S = 2000, 200
C = "baseline_to_end"


def main():
    diffs = {p: load_diff(p, C) for p in PANELS}
    uni = sorted(set.intersection(*[set(d.index) for d in diffs.values()]))
    X = {p: diffs[p].loc[uni].to_numpy(float) for p in PANELS}
    Xc = dict(X); Xc[BIG] = X[BIG] - np.median(X[BIG], axis=0, keepdims=True)
    n = {p: X[p].shape[1] for p in PANELS}
    print("universe", len(uni), n, flush=True)
    rng = np.random.default_rng(SEED)
    rows = []
    for a in PANELS:
        for b in PANELS:
            if a == b:
                continue
            r = {"discovery": a, "replication": b, **agree(X[a], X[b], B, rng)}
            pw = sorted(set(diffs[a].index) & set(diffs[b].index))
            o = agree(diffs[a].loc[pw].to_numpy(float), diffs[b].loc[pw].to_numpy(float))
            r.update(n_genes_pairwise=len(pw), rho_pairwise=o["rho"], same_sign_pairwise=o["same_sign"])
            if BIG in (a, b):
                o = agree(Xc[a], Xc[b])
                r.update(rho_centred=o["rho"], k_centred=o["k_disc_fdr05"], same_sign_centred=o["same_sign"],
                         chance_centred=o.get("chance"))
            rows.append(r); print(a, b, round(r["rho"], 3), round(r["same_sign"], 3), flush=True)
    tab = pd.DataFrame(rows)

    rng = np.random.default_rng(SEED + 1)
    G = X[BIG]; N = n[BIG]; sizes = sorted({(110 if a == BIG else n[a], 110 if b == BIG else n[b])
                                              for a in PANELS for b in PANELS if a != b})
    ceil = {s: [] for s in sizes}
    for i in range(S):
        perm = rng.permutation(N)
        for na, nb in sizes:
            o = agree(G[:, perm[:na]], G[:, perm[N - nb:]])
            ceil[(na, nb)].append((o["rho"], o["same_sign"], o["same_sig"], o["k_disc_fdr05"]))
        if (i + 1) % 50 == 0:
            print("ceiling", i + 1, flush=True)
    for j, nm in enumerate(["rho", "same_sign", "same_sig", "k"]):
        col = []
        for _, r in tab.iterrows():
            key = (110 if r.discovery == BIG else n[r.discovery], 110 if r.replication == BIG else n[r.replication])
            col.append(np.nanpercentile(np.array(ceil[key], float)[:, j], [50, 2.5, 97.5]))
        col = np.array(col)
        tab[nm + "_ceiling"], tab[nm + "_ceiling_lo"], tab[nm + "_ceiling_hi"] = col[:, 0], col[:, 1], col[:, 2]
    tab.to_csv(HERE / "p12_v2.tsv", sep="\t", index=False)
    json.dump({"fingerprint": fingerprint([(p, C) for p in PANELS]), "B": B, "S": S, "seed": SEED,
               "universe_genes": len(uni), "n": n}, open(HERE / "p12_v2.meta.json", "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    sys.exit(main())
