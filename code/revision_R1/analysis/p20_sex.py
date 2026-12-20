#!/usr/bin/env python3
"""Revision R1, P20 (D62): women and men in DiOGenes, baseline to end of the low-calorie diet.
Rule logged in 03_ledger/DECISIONS.md and committed (repo 9e641ae) before this ran.

Sex: the deposit records none, so expression sex is used (XIST against the mean of seven Y-linked genes, baseline
and end-of-diet samples must agree); the last digit of the participant ID is compared with it and reported.
Groups: n = size of the smaller sex group (at most 105). 200 draws: the smaller group (n drawn if capped) against n
drawn without replacement from the larger. Reference, 200 draws: two disjoint groups of n from all participants.
S1 same-sign share among the genes at FDR < 0.05 in the discovery group (both directions) with its chance level;
S2 Spearman rho of d; S3 Welch test of the within-person change, women against men, BH over the universe.
Intervals for S1 and S2: median over the 200 draws +/- 1.96 SD over B resamples in which women and men are each
resampled with replacement (n per group). Seeds: SEED+20 (draws), SEED+21 (reference), SEED+22 (resamples).
Output: p20_sex.json, p20_sex_genes.tsv. Runs in a few minutes; re-run from scratch if interrupted.
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, agree, bh, panel_stats, fingerprint
from p12_v2 import PANELS, BIG, C

S, B = 200, 1000
YG = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"]

diffs = {p: load_diff(p, C) for p in PANELS}
uni = sorted(set.intersection(*[set(d.index) for d in diffs.values()])); assert len(uni) == 11475, len(uni)
D = diffs[BIG].loc[uni]; parts = list(D.columns); N = len(parts); assert N == 211, N
e = pd.read_parquet(HERE / "panels" / f"{BIG}.expr.parquet")
pr = pd.read_csv(HERE / "effects" / f"{BIG}__{C}.pairs.tsv", sep="\t", dtype=str).set_index("participant").loc[parts]
yg = [g for g in YG if g in e.index]; assert "XIST" in e.index and len(yg) >= 4, yg
score = {v: e.loc["XIST", pr[v]].to_numpy(float) - e.loc[yg, pr[v]].mean().to_numpy(float) for v in ("pre", "post")}
cut = {v: (score[v].max() + score[v].min()) / 2 for v in score}
fem = {v: score[v] > cut[v] for v in score}
gap = {v: float(np.min(np.abs(score[v] - cut[v]))) for v in score}
disagree = [p for p, a, b in zip(parts, fem["pre"], fem["post"]) if a != b]
female = fem["pre"].copy()
suffix = np.array([p.rsplit("-", 1)[-1] for p in parts])
tab = pd.crosstab(pd.Series(suffix, name="id_suffix"), pd.Series(np.where(female, "F", "M"), name="expr_sex"))
print(tab, "\nvisits disagree:", disagree, "min gap to cut:", gap, flush=True)
W = D.to_numpy(float)[:, female]; M = D.to_numpy(float)[:, ~female]; nw, nm = W.shape[1], M.shape[1]
n = min(nw, nm, 105); print("women", nw, "men", nm, "n per group", n, flush=True)


def both(A, Bm):
    a = agree(A, Bm); b = agree(Bm, A)
    return [a["same_sign"], a.get("chance", np.nan), a["k_disc_fdr05"], b["same_sign"], b.get("chance", np.nan), b["k_disc_fdr05"], a["rho"]]


COLS = ["S1_w_to_m", "chance_w_to_m", "k_women", "S1_m_to_w", "chance_m_to_w", "k_men", "S2_rho"]
rng = np.random.default_rng(SEED + 20); obs = []
for i in range(S):
    obs.append(both(W[:, rng.choice(nw, n, replace=False)], M[:, rng.choice(nm, n, replace=False)]))
obs = np.array(obs, float)
rng = np.random.default_rng(SEED + 21); ref = []; A = D.to_numpy(float)
for i in range(S):
    perm = rng.permutation(N); ref.append(both(A[:, perm[:n]], A[:, perm[n:2 * n]]))
ref = np.array(ref, float)
rng = np.random.default_rng(SEED + 22); bt = []
for i in range(B):
    bt.append(both(W[:, rng.integers(0, nw, n)], M[:, rng.integers(0, nm, n)]))
    if (i + 1) % 250 == 0: print("resample", i + 1, flush=True)
bt = np.array(bt, float)
out = {"n_participants": N, "women": int(nw), "men": int(nm), "n_per_group": int(n), "universe_genes": len(uni), "draws": S, "resamples": B,
       "seeds": {"draws": SEED + 20, "reference": SEED + 21, "resamples": SEED + 22},
       "sex_source": "expression sex (XIST minus mean of Y-linked genes); the deposit records no sex",
       "sex_visits_disagree": disagree, "sex_min_gap_to_cut": gap, "id_suffix_by_expr_sex": {str(k): {str(c): int(v) for c, v in r.items()} for k, r in tab.to_dict("index").items()},
       "fingerprint": fingerprint([(p, C) for p in PANELS])}
for j, c in enumerate(COLS):
    med = float(np.nanmedian(obs[:, j])); sd = float(np.nanstd(bt[:, j], ddof=1))
    out[c] = {"median": med, "lo": med - 1.96 * sd, "hi": med + 1.96 * sd, "draw_p2.5": float(np.nanpercentile(obs[:, j], 2.5)), "draw_p97.5": float(np.nanpercentile(obs[:, j], 97.5)),
              "reference_median": float(np.nanmedian(ref[:, j])), "reference_p2.5": float(np.nanpercentile(ref[:, j], 2.5)), "reference_p97.5": float(np.nanpercentile(ref[:, j], 97.5))}
    out[c]["share_of_reference_draws_below_median"] = float(np.mean(ref[:, j] < med))
# S3: Welch test of the change, all women against all men
t, p = stats.ttest_ind(W, M, axis=1, equal_var=False); q = bh(p)
dw, _, qw = panel_stats(W); dm, _, qm = panel_stats(M)
g = pd.DataFrame({"gene": uni, "mean_change_women": W.mean(axis=1), "mean_change_men": M.mean(axis=1), "d_women": dw, "d_men": dm, "q_women": qw, "q_men": qm, "welch_t": t, "welch_p": p, "welch_q": q})
g.sort_values("welch_p").to_csv(HERE / "p20_sex_genes.tsv", sep="\t", index=False, lineterminator="\n")
sig = g[g.welch_q < 0.05]
out["S3"] = {"genes_fdr05": int(len(sig)), "genes_p05": int((p < 0.05).sum()), "expected_p05_by_chance": round(0.05 * len(uni)), "opposite_sign_among_fdr05": int((np.sign(sig.mean_change_women) != np.sign(sig.mean_change_men)).sum()),
             "genes": sig.sort_values("welch_p").gene.tolist() if len(sig) <= 30 else None, "top10": g.sort_values("welch_p").gene.head(10).tolist()}
out["full_groups"] = {"changed_fdr05_women": int((qw < 0.05).sum()), "changed_fdr05_men": int((qm < 0.05).sum()), "rho_d_full": float(stats.spearmanr(dw, dm)[0])}
json.dump(out, open(HERE / "p20_sex.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ("fingerprint",)}, indent=1))
