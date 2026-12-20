#!/usr/bin/env python3
"""Revision R1, P7 additions (asked for in request C06):
1. Participant-level uncertainty for the within-cohort statistics: participants resampled with replacement,
   then the UNIQUE people drawn are split into disjoint halves (copies of a person stay in one half, so the
   shared baseline never crosses halves). Interval = split-median estimate from p7_within.tsv +/- 1.96 SD of B draws
   (the SD includes split-to-split variation, so it is on the wide side).
2. Does the part undone after the diet replicate between cohorts? agreement of end->third-visit change in
   GSE141221 with end->weight-stable change in GSE77962 (independent cohorts; both resampled).
3. Lipogenesis genes: standardized change at each visit and after bypass.
Output: p7_extra_within_ci.tsv, p7_extra_rebound.tsv, p7_extra_lipogenesis.tsv
"""
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff, agree, panel_stats

B = 500
uni = pd.read_csv(HERE / "p12_universe.txt")["gene"].tolist()
rng = np.random.default_rng(SEED + 70)
est = pd.read_csv(HERE / "p7_within.tsv", sep="\t").set_index(["panel", "statistic"])["median"]
rows = []
for p in ("gse141221_adipose", "gse77962_adipose"):
    E, St = (load_diff(p, c).loc[uni].to_numpy(float) for c in ("baseline_to_end_all3", "baseline_to_stable"))
    n = E.shape[1]; acc = []
    for i in range(B):
        draw = rng.integers(0, n, n); u = rng.permutation(np.unique(draw)); half = set(u[: len(u) // 2].tolist())
        a = np.array([j for j in draw if j in half]); b = np.array([j for j in draw if j not in half])
        ee = agree(E[:, a], E[:, b]); es = agree(E[:, a], St[:, b])
        da, _, qa = panel_stats(E[:, a]); disc = qa < 0.05; sg = np.sign(da[disc])
        ret = (sg * St[:, b].mean(axis=1)[disc]).sum() / (sg * E[:, b].mean(axis=1)[disc]).sum() if disc.any() else np.nan
        acc.append({"rho_end_end": ee["rho"], "rho_end_stable": es["rho"], "same_sign_end_end": ee["same_sign"],
                    "same_sign_end_stable": es["same_sign"], "retained": ret})
        if (i + 1) % 100 == 0:
            print(p, i + 1, flush=True)
    acc = pd.DataFrame(acc)
    for c in acc:
        sd = float(np.nanstd(acc[c], ddof=1)); e = float(est[(p, c)])
        rows.append({"panel": p, "n": n, "statistic": c, "estimate": e, "lo": e - 1.96 * sd, "hi": e + 1.96 * sd,
                     "boot_sd": sd, "boot_mean": float(np.nanmean(acc[c])), "draws_used": int(acc[c].notna().sum())})
pd.DataFrame(rows).to_csv(HERE / "p7_extra_within_ci.tsv", sep="\t", index=False)

R1 = load_diff("gse141221_adipose", "end_to_stable").loc[uni].to_numpy(float)
R2 = load_diff("gse77962_adipose", "end_to_stable").loc[uni].to_numpy(float)
pd.DataFrame([{"discovery": a, "replication": b, **agree(x, y, 1000, rng)} for a, b, x, y in
              (("gse141221 end->third", "gse77962 end->stable", R1, R2),
               ("gse77962 end->stable", "gse141221 end->third", R2, R1))]).to_csv(HERE / "p7_extra_rebound.tsv", sep="\t", index=False)

genes = ["SCD", "FASN", "ELOVL6", "ACACA", "ACLY", "ME1", "SREBF1", "LEP"]
tabs = [("gse141221_adipose", "baseline_to_end_all3"), ("gse141221_adipose", "baseline_to_stable"),
        ("gse77962_adipose", "baseline_to_end_all3"), ("gse77962_adipose", "baseline_to_stable"),
        ("gse84046_adipose", "baseline_to_end"), ("gse43471_adipose", "baseline_to_end"),
        ("gse199063_adipose", "baseline_to_end"), ("gse199063_adipose", "baseline_to_year5")]
out = {}
for p, c in tabs:
    D = load_diff(p, c).loc[uni]; d, pv, q = panel_stats(D.to_numpy(float))
    s = pd.DataFrame({"d": d, "q": q}, index=D.index).loc[genes]
    out[f"{p[:9]}:{c}"] = [f"{a:+.2f} (q={b:.2g})" for a, b in zip(s.d, s.q)]
pd.DataFrame(out, index=genes).T.to_csv(HERE / "p7_extra_lipogenesis.tsv", sep="\t")
print("done", flush=True)
