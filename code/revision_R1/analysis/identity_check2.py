#!/usr/bin/env python3
"""Revision R1: second look at the pairs the R check flagged as not one person (verify_step2).

Method (no gene ranking by person labels): centre every gene within visit, keep the 2,000 genes with the highest
remaining variance excluding named sex genes, regress out each sample's Y-gene score, and correlate samples.
For each labelled within-person pair: r, the rank of the partner among all other samples (1 = best match), and
the best-matching other participant. identity_check.py (fixed gene list) found too few usable genes on most
platforms and is kept only for its sex-change column.
Output: identity_check2.tsv; prints pairs whose partner is not the best match or r is below the 99.9th
centile of different-person values.
"""
import numpy as np, pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANELS = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose",
          "gse83452_liver"]
SEXG = ["XIST", "TSIX", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y", "TTTY15",
        "TTTY14", "PRKY", "TMSB4Y", "LINC00278"]
out = []
for p in PANELS:
    e = pd.read_parquet(HERE / "panels" / f"{p}.expr.parquet")
    s = pd.read_csv(HERE / "panels" / f"{p}.samples.tsv", sep="\t", dtype=str)
    s = s[s["sample"].isin(e.columns)].reset_index(drop=True)
    X = e[s["sample"]].copy()
    yg = [g for g in SEXG[2:] if g in X.index]; ys = X.loc[yg].mean().to_numpy() if yg else np.zeros(len(s))
    for v, idx in s.groupby("visit").groups.items():
        cols = s.loc[idx, "sample"]; X[cols] = X[cols].sub(X[cols].mean(axis=1), axis=0)
    X = X.drop(index=[g for g in SEXG if g in X.index])
    A = X.to_numpy(float)
    if np.std(ys) > 0.5:
        yc = ys - ys.mean(); A = A - np.outer(A @ yc / (yc @ yc), yc)
    A = A[np.argsort(-A.var(axis=1))[:2000]]
    R = np.corrcoef(A.T); np.fill_diagonal(R, np.nan)
    R = pd.DataFrame(R, index=s["sample"].values, columns=s["sample"].values)
    part = dict(zip(s["sample"], s["participant"])); vis = dict(zip(s["sample"], s["visit"]))
    diff = R.to_numpy()[np.array([[part[a] != part[b] for b in R.columns] for a in R.index])]
    thr = float(np.nanpercentile(diff, 99.9)); rows = []
    for pid, g in s.groupby("participant"):
        ss = list(g["sample"])
        for a in ss:
            for b in ss:
                if a == b:
                    continue
                others = R.loc[a].drop([x for x in ss if x != b])
                rank = int((others > R.loc[a, b]).sum()) + 1; best = others.drop(b).idxmax()
                rows.append({"panel": p, "participant": pid, "a": a, "visit_a": vis[a], "b": b, "visit_b": vis[b],
                             "r": R.loc[a, b], "partner_rank": rank, "best_other": best,
                             "best_other_participant": part[best], "best_other_r": R.loc[a, best], "threshold": thr})
    w = pd.DataFrame(rows); out.append(w)
    bad = w[(w.partner_rank > 1) | (w.r < thr)]
    print(f"\n{p}: samples {len(s)}; same-label r median {w.r.median():.2f}; different-person 99.9th centile {thr:.2f}; "
          f"participants with a flagged pair: {sorted(bad.participant.unique())}")
    print(bad[["participant", "visit_a", "visit_b", "r", "partner_rank", "best_other_participant", "best_other_r"]]
          .round(2).to_string(index=False) if len(bad) < 60 else f"{len(bad)} rows")
pd.concat(out).to_csv(HERE / "identity_check2.tsv", sep="\t", index=False)
