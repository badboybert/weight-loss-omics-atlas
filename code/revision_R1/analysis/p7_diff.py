#!/usr/bin/env python3
"""Revision R1, additions asked for in request C08 (2c) and C09 (flags 2-4).
1. Difference between later-visit and end-of-diet agreement with bypass, per three-visit cohort:
   delta = rho(later visit, bypass) - rho(end of diet, bypass), same people on the diet side, P12 universe.
   Interval: participants of the diet cohort (one draw used for BOTH visits) and of the bypass cohort resampled,
   B draws; delta +/- 1.96 bootstrap SD (as in replib). Bypass at 2 years (n = 49) and at 5 years (n = 36).
2. The four lipogenesis enzymes, SCD and LEP: mean within-person log2 change with its 95 % CI (paired t), beside
   the standardized change and the FDR already in p7_extra_lipogenesis.tsv (BH inside the P12 universe).
3. P12b, the part that bears on "milder restriction": agreement with bypass at 2 years of the two GSE77962 arms at
   the end of the diet (1,250 kcal/day for 12 weeks vs 500 kcal/day for 5 weeks), and their difference
   (arms are different people, so the two arms are resampled independently).
4. Do the genes of the shared undone component (p17_input_genes.tsv) oppose their own diet change?
Output: p7_diff.tsv, p7_lipogenesis_effects.tsv, p12b_arms_vs_bypass.tsv, p17_opposition.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

B = 1000
rng = np.random.default_rng(SEED + 71)
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist()
L = lambda p, c: load_diff(p, c).loc[uni]
sp = lambda x, y: float(np.corrcoef(stats.rankdata(x), stats.rankdata(y))[0, 1])
dstat = lambda M: panel_stats(M)[0]
byp = {"2y": L("gse199063_adipose", "baseline_to_end").to_numpy(float), "5y": L("gse199063_adipose", "baseline_to_year5").to_numpy(float)}

rows = []
for p in ("gse141221_adipose", "gse77962_adipose"):
    E, S = L(p, "baseline_to_end_all3"), L(p, "baseline_to_stable")
    assert list(E.columns) == list(S.columns)
    E, S = E.to_numpy(float), S.to_numpy(float); n = E.shape[1]
    for h, Y in byp.items():
        dy = dstat(Y); re, rs = sp(dstat(E), dy), sp(dstat(S), dy); dr = np.empty(B)
        for i in range(B):
            a = rng.integers(0, n, n); b = rng.integers(0, Y.shape[1], Y.shape[1]); db = dstat(Y[:, b])
            dr[i] = sp(dstat(S[:, a]), db) - sp(dstat(E[:, a]), db)
        sd = float(dr.std(ddof=1)); d = rs - re
        rows.append({"cohort": p, "n": n, "bypass": h, "n_bypass": Y.shape[1], "rho_end": re, "rho_later": rs, "delta": d,
                     "delta_lo": d - 1.96 * sd, "delta_hi": d + 1.96 * sd, "boot_sd": sd,
                     "share_draws_delta_above_0": float((dr > 0).mean())})
    print(p, "done", flush=True)
pd.DataFrame(rows).to_csv(HERE / "p7_diff.tsv", sep="\t", index=False)

genes = ["ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP"]
tabs = [("gse141221_adipose", "baseline_to_end_all3", "end of diet"), ("gse141221_adipose", "baseline_to_stable", "later visit"),
        ("gse77962_adipose", "baseline_to_end_all3", "end of diet"), ("gse77962_adipose", "baseline_to_stable", "later visit"),
        ("gse84046_adipose", "baseline_to_end", "end of diet"), ("gse43471_adipose", "baseline_to_end", "during programme"),
        ("gse199063_adipose", "baseline_to_end", "2 y after bypass"), ("gse199063_adipose", "baseline_to_year5", "5 y after bypass")]
rows = []
for p, c, lab in tabs:
    D = L(p, c); M = D.to_numpy(float); d, pv, q = panel_stats(M); n = M.shape[1]
    m = M.mean(axis=1); se = M.std(axis=1, ddof=1) / np.sqrt(n); tc = stats.t.ppf(0.975, n - 1)
    x = pd.DataFrame({"mean_log2_change": m, "lo": m - tc * se, "hi": m + tc * se, "standardized_change": d, "fdr": q}, index=D.index).loc[genes]
    for g, r in x.iterrows():
        rows.append({"panel": p, "contrast": c, "phase": lab, "n": n, "gene": g, **r.to_dict()})
pd.DataFrame(rows).to_csv(HERE / "p7_lipogenesis_effects.tsv", sep="\t", index=False)

A1, A2 = L("gse77962_adipose", "baseline_to_end_LCD").to_numpy(float), L("gse77962_adipose", "baseline_to_end_VLCD").to_numpy(float)
Y = byp["2y"]; dy = dstat(Y); r1, r2 = sp(dstat(A1), dy), sp(dstat(A2), dy); dr = np.empty((B, 3))
for i in range(B):
    db = dstat(Y[:, rng.integers(0, Y.shape[1], Y.shape[1])])
    x1 = sp(dstat(A1[:, rng.integers(0, A1.shape[1], A1.shape[1])]), db); x2 = sp(dstat(A2[:, rng.integers(0, A2.shape[1], A2.shape[1])]), db)
    dr[i] = (x1, x2, x1 - x2)
sd = dr.std(axis=0, ddof=1)
pd.DataFrame([{"arm": "LCD 1,250 kcal/day, 12 weeks", "n": A1.shape[1], "rho_with_bypass_2y": r1, "lo": r1 - 1.96 * sd[0], "hi": r1 + 1.96 * sd[0]},
              {"arm": "VLCD 500 kcal/day, 5 weeks", "n": A2.shape[1], "rho_with_bypass_2y": r2, "lo": r2 - 1.96 * sd[1], "hi": r2 + 1.96 * sd[1]},
              {"arm": "LCD minus VLCD", "n": A1.shape[1] + A2.shape[1], "rho_with_bypass_2y": r1 - r2, "lo": r1 - r2 - 1.96 * sd[2], "hi": r1 - r2 + 1.96 * sd[2]},
              {"arm": "LCD vs VLCD (each other)", "n": A1.shape[1] + A2.shape[1], "rho_with_bypass_2y": sp(dstat(A1), dstat(A2))}]
             ).to_csv(HERE / "p12b_arms_vs_bypass.tsv", sep="\t", index=False)

g = pd.read_csv(HERE / "p17_input_genes.tsv", sep="\t")
rows = []
for p in ("gse141221_adipose", "gse77962_adipose"):
    D = load_diff(p, "baseline_to_end_all3"); d = pd.Series(panel_stats(D.to_numpy(float))[0], index=D.index)
    for s in ("up_after_diet", "down_after_diet"):
        x = d.reindex(g.gene[g.set == s]).dropna()
        rows.append({"cohort": p, "set": s, "genes": len(x), "share_down_during_diet": float((x < 0).mean()), "share_up_during_diet": float((x > 0).mean())})
pd.DataFrame(rows).to_csv(HERE / "p17_opposition.tsv", sep="\t", index=False)
for f in ("p7_diff.tsv", "p12b_arms_vs_bypass.tsv", "p17_opposition.tsv"):
    print(pd.read_csv(HERE / f, sep="\t").round(3).to_string())
