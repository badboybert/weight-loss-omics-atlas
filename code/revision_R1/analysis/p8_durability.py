#!/usr/bin/env python3
"""Revision R1, P8: two and five years after gastric bypass (GSE199063), women with all three visits.
P12 gene universe. Every comparison of two responses is made ACROSS disjoint halves of participants (A, B), so no
sample is on both sides (baseline -> 2 y and 2 y -> 5 y share the 2-year sample; baseline -> 2 y and
baseline -> 5 y share the baseline sample).
  rho_2y_2y        baseline->2y in A vs baseline->2y in B                    (same-visit ceiling)
  rho_2y_5y        baseline->2y in A vs baseline->5y in B
  same_sign_*      among A's FDR < 0.05 genes (baseline->2y), share with the same sign in B's contrast
  retained_5y      for those genes, signed by A: sum of B's baseline->5y mean change / sum of B's baseline->2y
  rho_2y_late      baseline->2y in A vs 2y->5y in B (negative = part of the 2-year change undone by year 5)
Estimate = median over S splits; interval = estimate +/- 1.96 SD over participant-bootstrap draws (people
resampled, the unique people split; as p7_extra.py).
Controls (28 non-operated women; unpaired; BMI 27; array batch not stated): genes differing between baseline and
controls are selected in half A against half of the controls (Welch t, FDR < 0.05) and evaluated in half B
against the other controls: gap_remaining_<visit> = sum over those genes of sign x (B's visit mean - control mean)
divided by the same sum at baseline. 1 = as far from controls as before surgery; 0 = at the control level.
Weight-stable versus regain (source's 7 % rule) is NOT run: the deposit carries no weight per participant.
Output: p8_splits.tsv, p8_summary.tsv, p8.meta.json
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats, agree, bh

S, B = 200, 500
rng = np.random.default_rng(SEED + 8)
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist()
P = "gse199063_adipose"
D2, D5, DL = load_diff(P, "baseline_to_end"), load_diff(P, "baseline_to_year5"), load_diff(P, "year2_to_year5")
ids = [c for c in D5.columns if c in set(D2.columns) & set(DL.columns)]
D2, D5, DL = (x.loc[uni, ids].to_numpy(float) for x in (D2, D5, DL)); n = len(ids)
expr = pd.read_parquet(HERE / "panels" / f"{P}.expr.parquet").loc[uni]
sm = pd.read_csv(HERE / "panels" / f"{P}.samples.tsv", sep="\t")
ctrl = expr[sm[sm.visit == "control"]["sample"].tolist()].to_numpy(float)
vis = {v: expr[sm[sm.visit == v].set_index("participant").loc[ids, "sample"].tolist()].to_numpy(float) for v in ("baseline", "year2", "year5")}
nc = ctrl.shape[1]
sp = lambda x, y: float(np.corrcoef(stats.rankdata(x), stats.rankdata(y))[0, 1])


def one(a, b, ca, cb):
    ee, e5 = agree(D2[:, a], D2[:, b]), agree(D2[:, a], D5[:, b])
    da, _, qa = panel_stats(D2[:, a]); disc = qa < 0.05; sg = np.sign(da[disc])
    ret = float((sg * D5[:, b].mean(axis=1)[disc]).sum() / (sg * D2[:, b].mean(axis=1)[disc]).sum()) if disc.any() else np.nan
    out = {"rho_2y_2y": ee["rho"], "rho_2y_5y": e5["rho"], "same_sign_2y_2y": ee["same_sign"], "same_sign_2y_5y": e5["same_sign"],
           "retained_5y": ret, "rho_2y_late": sp(da, panel_stats(DL[:, b])[0]), "k_disc": int(disc.sum())}
    # controls: select in A vs controls ca, evaluate in B vs controls cb
    x, y = vis["baseline"][:, a], ctrl[:, ca]
    t, p = stats.ttest_ind(x, y, axis=1, equal_var=False); sel = bh(np.nan_to_num(p, nan=1.0)) < 0.05; s = np.sign(t[sel])
    cm = ctrl[:, cb].mean(axis=1)[sel]
    gap = {v: float((s * (vis[v][:, b].mean(axis=1)[sel] - cm)).sum()) for v in vis}
    out["k_differ_from_controls"] = int(sel.sum())
    for v in ("year2", "year5"):
        out[f"gap_remaining_{v}"] = gap[v] / gap["baseline"] if sel.any() and gap["baseline"] != 0 else np.nan
    return out


rows = []
for _ in range(S):
    perm = rng.permutation(n); cp = rng.permutation(nc)
    rows.append(one(perm[: n // 2], perm[n // 2:], cp[: nc // 2], cp[nc // 2:]))
sp_ = pd.DataFrame(rows); sp_.to_csv(HERE / "p8_splits.tsv", sep="\t", index=False)
boot = []
for i in range(B):
    draw = rng.integers(0, n, n); u = rng.permutation(np.unique(draw)); half = set(u[: len(u) // 2].tolist())
    a = np.array([j for j in draw if j in half]); b = np.array([j for j in draw if j not in half])
    cd = rng.integers(0, nc, nc); cu = rng.permutation(np.unique(cd)); ch = set(cu[: len(cu) // 2].tolist())
    boot.append(one(a, b, np.array([j for j in cd if j in ch]), np.array([j for j in cd if j not in ch])))
    if (i + 1) % 100 == 0:
        print("boot", i + 1, flush=True)
bt = pd.DataFrame(boot)
rows = []
for c in sp_:
    est = float(np.nanmedian(sp_[c])); sd = float(np.nanstd(bt[c], ddof=1))
    rows.append({"statistic": c, "estimate": est, "lo": est - 1.96 * sd, "hi": est + 1.96 * sd, "split_lo": float(np.nanpercentile(sp_[c], 2.5)),
                 "split_hi": float(np.nanpercentile(sp_[c], 97.5)), "boot_sd": sd})
pd.DataFrame(rows).to_csv(HERE / "p8_summary.tsv", sep="\t", index=False)
full = {k: int((panel_stats(M)[2] < 0.05).sum()) for k, M in (("baseline_to_2y", D2), ("baseline_to_5y", D5), ("2y_to_5y", DL))}
d2, d5, dl = (panel_stats(M) for M in (D2, D5, DL))
late = dl[2] < 0.05
full["2y_to_5y_genes_opposing_their_2y_change"] = float((np.sign(dl[0][late]) != np.sign(d2[0][late])).mean()) if late.any() else None
json.dump({"n_three_visits": n, "controls": nc, "universe": len(uni), "S": S, "B": B, "full_sample_fdr05": full,
           "weight_stable_vs_regain": "not run: no weight per participant in the deposit"}, open(HERE / "p8.meta.json", "w"), indent=1)
print(n, nc, full); print(pd.DataFrame(rows).round(3).to_string())
