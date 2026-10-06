#!/usr/bin/env python
"""
CROSS-COHORT reproducibility of weight-loss methylation reversal: CENTRAL (E-MTAB-8956)
vs DIRECT-PLUS (E-MTAB-12527). Both whole blood, both diet RCTs, INDEPENDENT cohorts.

This is the independent-cohort UPGRADE of the within-DIRECT-PLUS split-half (n=128 vs 128):
instead of splitting one cohort, we correlate per-CpG rev_beta across two separate diet
blood cohorts on shared CpGs. Spearman(rev_beta) is the headline statistic.

Also reports: top-CpG (by CENTRAL |delta|) directional concordance, and a comparison vs
the lower-perturbation PREDIMED diet panel and the strong-perturbation Leipzig bariatric panel.
"""
import os
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(__file__)
MDIR = os.path.abspath(os.path.join(HERE, "..", "..", "data", "methylation"))

def load(name):
    df = pd.read_csv(os.path.join(MDIR, name), sep="\t", usecols=["cpg","delta_beta","q","base_sd"])
    return df.set_index("cpg")

central = load("central_emtab8956_reversal.tsv")
direct  = load("directplus_reversal.tsv")
print(f"CENTRAL CpGs: {len(central):,}  DIRECT-PLUS CpGs: {len(direct):,}")

def cross(a, b, na, nb):
    sh = a.index.intersection(b.index)
    x = a.loc[sh,"delta_beta"].to_numpy(); y = b.loc[sh,"delta_beta"].to_numpy()
    ok = np.isfinite(x) & np.isfinite(y); x,y = x[ok],y[ok]
    rho, p = stats.spearmanr(x, y)
    pr, pp = stats.pearsonr(x, y)
    # directional concordance among CpGs each cohort calls notable (top decile |delta|)
    ax = np.abs(x); ay = np.abs(y)
    topx = ax >= np.quantile(ax, 0.90); topy = ay >= np.quantile(ay, 0.90)
    both = topx & topy
    sign_conc = np.mean(np.sign(x[both]) == np.sign(y[both])) if both.sum() else np.nan
    print(f"\n[{na} vs {nb}] shared CpGs: {ok.sum():,}")
    print(f"  Spearman rho(rev_beta) = {rho:.4f}  (p={p:.2e})")
    print(f"  Pearson  r  (rev_beta) = {pr:.4f}  (p={pp:.2e})")
    print(f"  top-decile-|delta|-in-both CpGs: n={int(both.sum()):,}  sign concordance = {sign_conc:.3f}")
    return dict(pair=f"{na}_vs_{nb}", n_shared=int(ok.sum()), spearman=rho, spearman_p=p,
                pearson=pr, sign_conc_topdecile=sign_conc, n_topboth=int(both.sum()))

rows = [cross(central, direct, "CENTRAL", "DIRECTPLUS")]

# Agreement among CpGs reaching q < 0.10 in BOTH cohorts (Fig. 1d middle bar; the manuscript's "0.88 among the
# 4,196 CpGs"). This row used to be appended to the output by hand, with no generating code (found 2026-10-06).
sh = central.index.intersection(direct.index)
qa, qb = central.loc[sh, "q"].to_numpy(), direct.loc[sh, "q"].to_numpy()
xa, xb = central.loc[sh, "delta_beta"].to_numpy(), direct.loc[sh, "delta_beta"].to_numpy()
sel = (qa < 0.10) & (qb < 0.10) & np.isfinite(xa) & np.isfinite(xb)
rho_q, p_q = stats.spearmanr(xa[sel], xb[sel])
print(f"\n[CENTRAL vs DIRECTPLUS, q<0.10 in both] n={int(sel.sum()):,}  Spearman = {rho_q:.4f}")
q10_row = dict(pair="CENTRAL_vs_DIRECTPLUS_q10both", n_shared=int(sel.sum()), spearman=rho_q, spearman_p=p_q)

# secondary comparators (context for the headline)
for fn, nm in [("predimed_reversal.tsv","PREDIMED"), ("leipzig_reversal.tsv","LEIPZIG_bariatric")]:
    fp = os.path.join(MDIR, fn)
    if os.path.exists(fp):
        rows.append(cross(central, load(fn), "CENTRAL", nm))

res = pd.DataFrame(rows + [q10_row])   # q10 row last, so the pair rows keep their order
res["n_topboth"] = res["n_topboth"].astype("Int64")   # stays an integer column despite the q10 row's blank
outdir = os.path.join(os.path.dirname(HERE), "..", "signature-pivot", "results", "orphan")
outdir = os.path.abspath(outdir); os.makedirs(outdir, exist_ok=True)
op = os.path.join(outdir, "cross_cohort_central_directplus.tsv")
res.to_csv(op, sep="\t", index=False)
print(f"\nwrote {op}")
