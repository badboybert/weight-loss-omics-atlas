#!/usr/bin/env python3
"""Revision R1, plan P12 (+ the P14 ceiling, one computation): adipose replication between cohorts.

Universe: genes measured in all five adipose panels; FDR recomputed inside that universe.
For every ordered pair discovery -> replication:
  rho        Spearman of standardized mean change (mean / SD of change) over the universe
  same_sign  among discovery genes at FDR < 0.05, share with the same sign in the replication panel
  same_sig   ... share with the same sign and P < 0.05 in the replication panel
Intervals: bootstrap over participants within each panel (B draws, percentile 2.5-97.5).
Ceiling: the same statistics between disjoint participant subsets of GSE141221 drawn at the two panels'
sizes (S draws). Where a panel is GSE141221 itself, its subset is 110.
Pre-set verdict: a pair replicates if the lower bootstrap bound of same_sign exceeds 0.5.

Resumable: draws are appended to p12_draws.jsonl; a re-run continues from the last draw.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
PANELS = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose"]
BIG = "gse141221_adipose"
B, S, SEED = 2000, 200, 20261209


def load_diff(panel, contrast="baseline_to_end"):
    e = pd.read_parquet(HERE / "panels" / f"{panel}.expr.parquet")
    pr = pd.read_csv(HERE / "effects" / f"{panel}__{contrast}.pairs.tsv", sep="\t", dtype=str)
    return pd.DataFrame(e[pr["post"]].to_numpy(float) - e[pr["pre"]].to_numpy(float), index=e.index,
                        columns=pr["participant"])


def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def panel_stats(D):
    n = D.shape[1]; m = D.mean(axis=1); sd = D.std(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(sd > 0, m / sd, 0.0)
    p = 2 * stats.t.sf(np.abs(d) * np.sqrt(n), n - 1)
    return d, p, bh(p), stats.rankdata(d)


def pair_stats(a, b):
    da, pa, qa, ra = a; db, pb, qb, rb = b
    rho = float(np.corrcoef(ra, rb)[0, 1])
    disc = qa < 0.05; k = int(disc.sum())
    if k == 0:
        return rho, k, float("nan"), float("nan")
    same = np.sign(da[disc]) == np.sign(db[disc])
    return rho, k, float(same.mean()), float((same & (pb[disc] < 0.05)).mean())


def main():
    diffs = {p: load_diff(p) for p in PANELS}
    uni = sorted(set.intersection(*[set(d.index) for d in diffs.values()]))
    X = {p: diffs[p].loc[uni].to_numpy(float) for p in PANELS}
    n = {p: X[p].shape[1] for p in PANELS}
    print("universe genes:", len(uni), "n:", n, flush=True)
    pairs = [(a, b) for a in PANELS for b in PANELS if a != b]

    obs = {p: panel_stats(X[p]) for p in PANELS}
    rows = []
    for a, b in pairs:
        rho, k, ss, sg = pair_stats(obs[a], obs[b])
        rows.append({"discovery": a, "replication": b, "n_disc": n[a], "n_rep": n[b], "rho": rho,
                     "n_disc_fdr05": k, "same_sign": ss, "same_sig": sg})
    obs_tab = pd.DataFrame(rows)

    drawf = HERE / "p12_draws.jsonl"
    done = {"boot": 0, "ceil": 0}
    if drawf.exists():
        for line in open(drawf):
            done[json.loads(line)["kind"]] += 1
    out = open(drawf, "a")
    rng = np.random.default_rng(SEED)
    for i in range(B):
        st = {p: None for p in PANELS}
        idx = {p: rng.integers(0, n[p], n[p]) for p in PANELS}      # always drawn, so a resume stays in step
        if i < done["boot"]:
            continue
        st = {p: panel_stats(X[p][:, idx[p]]) for p in PANELS}
        rec = {"kind": "boot", "i": i, "v": {f"{a}>{b}": pair_stats(st[a], st[b]) for a, b in pairs}}
        out.write(json.dumps(rec) + "\n"); out.flush()
        if (i + 1) % 100 == 0:
            print(f"boot {i + 1}/{B}", flush=True)
    rng = np.random.default_rng(SEED + 1)
    G = X[BIG]; N = n[BIG]
    for i in range(S):
        perm = rng.permutation(N)
        if i < done["ceil"]:
            continue
        v = {}
        cache = {}
        for a, b in pairs:
            na = 110 if a == BIG else n[a]; nb = 110 if b == BIG else n[b]
            if (na, nb) not in cache:
                cache[(na, nb)] = pair_stats(panel_stats(G[:, perm[:na]]), panel_stats(G[:, perm[N - nb:]]))
            v[f"{a}>{b}"] = cache[(na, nb)]
        out.write(json.dumps({"kind": "ceil", "i": i, "v": v}) + "\n"); out.flush()
        if (i + 1) % 50 == 0:
            print(f"ceiling {i + 1}/{S}", flush=True)
    out.close()

    recs = [json.loads(l) for l in open(drawf)]
    boot = [r["v"] for r in recs if r["kind"] == "boot"]; ceil = [r["v"] for r in recs if r["kind"] == "ceil"]
    assert len(boot) == B and len(ceil) == S, (len(boot), len(ceil))
    names = ["rho", "k", "same_sign", "same_sig"]
    for j, nm in enumerate(names):
        if nm == "k":
            continue
        lo, hi, cm, clo, chi = [], [], [], [], []
        for a, b in pairs:
            key = f"{a}>{b}"
            x = np.array([r[key][j] for r in boot], float); c = np.array([r[key][j] for r in ceil], float)
            lo.append(np.nanpercentile(x, 2.5)); hi.append(np.nanpercentile(x, 97.5))
            cm.append(np.nanmedian(c)); clo.append(np.nanpercentile(c, 2.5)); chi.append(np.nanpercentile(c, 97.5))
        obs_tab[nm + "_lo"] = lo; obs_tab[nm + "_hi"] = hi
        obs_tab[nm + "_ceiling"] = cm; obs_tab[nm + "_ceiling_lo"] = clo; obs_tab[nm + "_ceiling_hi"] = chi
    obs_tab["replicates"] = obs_tab["same_sign_lo"] > 0.5
    obs_tab.to_csv(HERE / "p12_replication.tsv", sep="\t", index=False)
    pd.Series(uni, name="gene").to_csv(HERE / "p12_universe.txt", index=False)
    print(obs_tab[["discovery", "replication", "n_disc_fdr05", "rho", "rho_ceiling", "same_sign", "same_sign_lo",
                   "same_sign_ceiling", "same_sig", "same_sig_ceiling", "replicates"]].round(3).to_string())


if __name__ == "__main__":
    main()
