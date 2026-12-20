#!/usr/bin/env python3
"""Two atlas tables recomputed with the sample-identity exclusions of P4' applied (D95, 17 December 2026).

The submitted analysis paired all samples; the identity screen of 9 December 2026 found pairs that are not one person's
before-and-after samples. Until D95 the atlas stated the corrected n but still held the estimates of the full set.
  GSE28358 (Castaner et al., PBMC): pairs starting at OP23, OP27, OP33 and OP49bis left out, 22 -> 18.
  GSE193771 (Altmae et al., whole blood): E88_2 and E93 left out, E88 from E88_1 alone, 9 -> 8.
Otherwise as the submitted analysis: log2 scale, paired t test, the most variable probe or row per gene, BH within the table."""
import gzip, re, sys
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh
RAW = HERE.parents[2] / "data" / "transcriptome" / "raw"; AT = HERE / "atlas"


def table(pre, post, gene):
    d = post.to_numpy(float) - pre.to_numpy(float); n = d.shape[1]; se = d.std(1, ddof=1) / np.sqrt(n); m = d.mean(1)
    p = stats.ttest_rel(post.to_numpy(float), pre.to_numpy(float), axis=1)[1]
    t = pd.DataFrame({"feature": gene, "effect": m, "se": se, "n": n, "p": np.where(np.isfinite(p), p, 1.0)})
    return t


def gse28358():
    f = RAW / "GSE28358_series_matrix.txt.gz"; L = [x.rstrip("\n") for x in gzip.open(f, "rt")]
    row = lambda k, c="": [v.strip().strip('"') for v in next(x for x in L if x.startswith(k) and c in x).split("\t")[1:]]
    S = list(zip(row("!Sample_title"), row("!Sample_geo_accession"), [v.split(":")[1].strip() for v in row("!Sample_characteristics_ch1", "intervention")], [v.split(":")[1].strip() for v in row("!Sample_characteristics_ch1", "timepoint")]))
    P = [(a, b) for a, b in zip(S, S[1:]) if a[2] == b[2] and a[2] in ("olive oil", "nuts") and a[3] == "baseline" and b[3] == "3 months"]; assert len(P) == 22
    bad = {"OP23", "OP27", "OP33", "OP49bis"}; assert bad <= {a[0] for a, _ in P}; P = [x for x in P if x[0][0] not in bad]; assert len(P) == 18
    e = pd.read_csv(f, sep="\t", comment="!", index_col=0); pre, post = e[[a[1] for a, _ in P]], e[[b[1] for _, b in P]]
    ok = pd.concat([pre, post], axis=1).notna().all(axis=1); pre, post = pre[ok], post[ok]
    T = [x.rstrip("\n").split("\t") for x in open(RAW / "GPL571_full.txt", encoding="utf-8", errors="ignore")]
    i = next(k for k, x in enumerate(T) if x[0].startswith("!platform_table_begin")); j = T[i + 1].index("Gene Symbol")
    sym = {x[0]: x[j].strip() for x in T[i + 2:] if len(x) > j}; g = pd.Series([sym.get(k, "") for k in pre.index])
    t = table(pre, post, g.values); t["v"] = pd.concat([pre, post], axis=1).var(axis=1).values
    t = t[(g != "").values & ~g.str.contains("///", regex=False).values]
    return t.sort_values("v", ascending=False).drop_duplicates("feature")


def gse193771():
    raw = pd.concat([pd.read_csv(RAW / f"GSE193771_c_vs_e_rawPaired_red_mas1_{s}.txt.gz", sep="\t", index_col=0) for s in ("boys", "girls")], axis=1)
    kids = sorted({re.sub(r"_[12]$", "", c) for c in raw.columns if c.startswith("E")}); assert len(kids) == 10
    kids = [k for k in kids if k not in ("E88_2", "E93")]; assert len(kids) == 8
    pre, post = raw[[k + "_1" for k in kids]].astype(float), raw[[k + "_2" for k in kids]].astype(float)
    b = pd.concat([pre, post], axis=1); keep = ((b / b.sum() * 1e6) >= 1).sum(axis=1) >= 0.2 * b.shape[1]; pre, post, b = pre[keep], post[keep], b[keep]
    lc = lambda x: np.log2(x / x.sum() * 1e6 + 1); g = pd.Series(pre.index.astype(str)).str.replace(r"_\d+$", "", regex=True)
    t = table(lc(pre), lc(post), g.values); t["v"] = b.var(axis=1).values
    t = t[(g != "").values & ~g.str.match(r"^\d+$").values]
    return t.sort_values("v", ascending=False).drop_duplicates("feature")


if __name__ == "__main__":
    for name, f in (("gse28358_pbmc_diet_table", gse28358), ("gse193771_blood_exercise_table", gse193771)):
        p = AT / f"{name}__baseline_to_post.parquet"; old = pd.read_parquet(p); t = f().drop(columns="v").sort_values("feature").reset_index(drop=True)
        t["q"] = bh(t.p.to_numpy(float)); t["d"] = t.effect / (t.se * np.sqrt(t.n)); t = t[["feature", "effect", "se", "n", "p", "q", "d"]]; t["n"] = t.n.astype(old.n.dtype)
        for c in old.columns[7:]: t[c] = old[c].iloc[0]
        assert list(t.columns) == list(old.columns) and t.n.iloc[0] == old.n.iloc[0]; t.to_parquet(p, index=False); print(name, len(old), "->", len(t), "rows; n", t.n.iloc[0], "; FDR < 0.05:", int((t.q < 0.05).sum()))
