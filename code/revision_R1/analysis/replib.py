"""Revision R1: shared statistics for between-contrast agreement (P12, P7, P12b, P2, P8).

A contrast is a genes x participants matrix of within-person log2 changes (post - pre).
standardized change d = mean / SD of change; P from the paired t; BH FDR inside the stated gene universe.
agree(disc, rep): rho (Spearman of d over the universe), k (discovery genes at FDR < 0.05), same_sign and
same_sig (same sign, and same sign with replication P < 0.05) among the discovery genes, and `chance`, the
same-sign share expected if gene labels were shuffled (from each side's share of positive changes).
Intervals: participants of BOTH cohorts resampled (the discovery set is re-selected in each draw); estimate
+/- 1.96 bootstrap SD. The mean bootstrap shift is kept as `*_boot_shift` (resampling adds noise, so the shift
is negative; a percentile interval would sit below the estimate). Resampling the replication cohort alone gave
intervals up to four times too narrow when the discovery cohort was small (R check of 2026-12-09).
"""
import hashlib
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
SEED = 20261209


def files_for(panel, contrast):
    return [HERE / "panels" / f"{panel}.expr.parquet", HERE / "effects" / f"{panel}__{contrast}.pairs.tsv"]


def fingerprint(keys):
    h = hashlib.md5()
    for panel, contrast in sorted(set(keys)):
        for f in files_for(panel, contrast):
            h.update(f.name.encode()); h.update(f.read_bytes())
    return h.hexdigest()


_expr = {}


def load_diff(panel, contrast):
    if panel not in _expr:
        _expr[panel] = pd.read_parquet(files_for(panel, contrast)[0])
    e = _expr[panel]
    pr = pd.read_csv(files_for(panel, contrast)[1], sep="\t", dtype=str)
    assert pr["participant"].is_unique and len(pr) > 0, (panel, contrast)
    return pd.DataFrame(e[pr["post"]].to_numpy(float) - e[pr["pre"]].to_numpy(float), index=e.index,
                        columns=pr["participant"])


def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def panel_stats(D):
    """D: genes x participants array -> d, p, q"""
    n = D.shape[1]; m = D.mean(axis=1); sd = D.std(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(sd > 0, m / sd, 0.0)
    p = 2 * stats.t.sf(np.abs(d) * np.sqrt(n), n - 1)
    return d, p, bh(p)


def _pair(da, disc, db, pb):
    rho = float(np.corrcoef(stats.rankdata(da), stats.rankdata(db))[0, 1])
    k = int(disc.sum())
    if k == 0:
        return rho, k, np.nan, np.nan
    same = np.sign(da[disc]) == np.sign(db[disc])
    return rho, k, float(same.mean()), float((same & (pb[disc] < 0.05)).mean())


def agree(A, Bm, n_boot=0, rng=None):
    """A, Bm: genes x participants arrays on the same gene rows. Discovery = A."""
    da, pa, qa = panel_stats(A); db, pb, qb = panel_stats(Bm)
    disc = qa < 0.05
    rho, k, ss, sg = _pair(da, disc, db, pb)
    out = {"n_disc": A.shape[1], "n_rep": Bm.shape[1], "n_genes": A.shape[0], "k_disc_fdr05": k, "rho": rho,
           "same_sign": ss, "same_sig": sg}
    if k:
        fa = float((da[disc] > 0).mean()); fb = float((db > 0).mean())
        out["chance"] = fa * fb + (1 - fa) * (1 - fb)
    if n_boot:
        na, nb = A.shape[1], Bm.shape[1]; draws = np.empty((n_boot, 3))
        for i in range(n_boot):
            d1, _, q1 = panel_stats(A[:, rng.integers(0, na, na)])
            d2, p2, _ = panel_stats(Bm[:, rng.integers(0, nb, nb)])
            r = _pair(d1, q1 < 0.05, d2, p2); draws[i] = (r[0], r[2], r[3])
        for j, nm in enumerate(["rho", "same_sign", "same_sig"]):
            sd = float(np.nanstd(draws[:, j], ddof=1)); est = out[nm]
            lo, hi = est - 1.96 * sd, est + 1.96 * sd
            if nm != "rho":
                lo, hi = max(lo, 0.0), min(hi, 1.0)
            out[nm + "_lo"], out[nm + "_hi"] = lo, hi
            out[nm + "_boot_shift"] = float(np.nanmean(draws[:, j]) - est)
    return out
