#!/usr/bin/env python3
"""Revision R1, P7: end of active weight loss versus weight-stable, same people (GSE141221 n=112, GSE77962 n=46).

Gene universe: the P12 universe (genes measured in all five adipose panels), so values compare with P12.
Part A, within cohort. The two responses share each person's baseline sample, so they are never compared in
the same people: participants are split into disjoint halves A and B (S splits).
  end_end      agreement of baseline->end in A with baseline->end in B           (ceiling)
  end_stable   agreement of baseline->end in A with baseline->weight-stable in B
  end_rebound  rho of baseline->end in A with end->weight-stable in B (negative = change undone after the diet)
  retained     for genes at FDR < 0.05 in A (baseline->end), signed by A: sum of B's baseline->stable mean change
               over sum of B's baseline->end mean change (share of the end-of-diet change still present)
Reported: median and 2.5-97.5 percentiles over splits.
Part B, between cohorts: every ordered pair of contrasts from different cohorts, by sampling phase
(replib.agree, participants of both cohorts resampled).
Output: p7_within.tsv, p7_between.tsv, p7.meta.json.
"""
import json
import numpy as np, pandas as pd
from replib import HERE, SEED, load_diff, agree, panel_stats, fingerprint

S, B = 200, 1000
WITHIN = ["gse141221_adipose", "gse77962_adipose"]
BETWEEN = [("gse141221_adipose", "baseline_to_end_all3", "end of diet"),
           ("gse141221_adipose", "baseline_to_stable", "after 26 weeks of ad libitum diets"),
           ("gse77962_adipose", "baseline_to_end_all3", "end of diet"),
           ("gse77962_adipose", "baseline_to_stable", "after 4 weeks at energy balance"),
           ("gse84046_adipose", "baseline_to_end", "end of diet"),
           ("gse43471_adipose", "baseline_to_end", "during programme"),
           ("gse199063_adipose", "baseline_to_end", "weight-stable, 2 y after bypass"),
           ("gse199063_adipose", "baseline_to_year5", "5 y after bypass")]


def main():
    uni = sorted(set.intersection(*[set(load_diff(p, "baseline_to_end").index) for p in
                                    ("gse84046_adipose", "gse141221_adipose", "gse43471_adipose",
                                     "gse77962_adipose", "gse199063_adipose")]))
    pd.Series(uni, name="gene").to_csv(HERE / "p12_universe.txt", index=False)
    rng = np.random.default_rng(SEED + 7)
    rows = []
    for p in WITHIN:
        E, St, R = (load_diff(p, c).loc[uni] for c in ("baseline_to_end_all3", "baseline_to_stable", "end_to_stable"))
        assert list(E.columns) == list(St.columns) == list(R.columns), p
        E, St, R = E.to_numpy(float), St.to_numpy(float), R.to_numpy(float); n = E.shape[1]
        full = {c: int((panel_stats(M)[2] < 0.05).sum()) for c, M in (("end", E), ("stable", St), ("rebound", R))}
        acc = []
        for _ in range(S):
            perm = rng.permutation(n); a, b = perm[: n // 2], perm[n // 2:]
            ee = agree(E[:, a], E[:, b]); es = agree(E[:, a], St[:, b])
            da, _, qa = panel_stats(E[:, a]); disc = qa < 0.05; sg = np.sign(da[disc])
            ret = float((sg * St[:, b].mean(axis=1)[disc]).sum() / (sg * E[:, b].mean(axis=1)[disc]).sum())
            rb = float(np.corrcoef(*(pd.Series(x).rank().to_numpy() for x in (da, panel_stats(R[:, b])[0])))[0, 1])
            acc.append({"rho_end_end": ee["rho"], "rho_end_stable": es["rho"], "rho_end_rebound": rb,
                        "k_disc": ee["k_disc_fdr05"], "same_sign_end_end": ee["same_sign"],
                        "same_sign_end_stable": es["same_sign"], "same_sig_end_end": ee["same_sig"],
                        "same_sig_end_stable": es["same_sig"], "chance_end_stable": es.get("chance", np.nan),
                        "retained": ret})
        acc = pd.DataFrame(acc)
        for c in acc:
            q = np.nanpercentile(acc[c], [50, 2.5, 97.5])
            rows.append({"panel": p, "n": n, "half": n // 2, "statistic": c, "median": q[0], "lo": q[1], "hi": q[2]})
        for c, v in full.items():
            rows.append({"panel": p, "n": n, "half": n, "statistic": f"full_sample_fdr05_{c}", "median": v})
        print(p, "within done", flush=True)
    pd.DataFrame(rows).to_csv(HERE / "p7_within.tsv", sep="\t", index=False)

    X = {(p, c): load_diff(p, c).loc[uni].to_numpy(float) for p, c, _ in BETWEEN}
    rows = []
    for pa, ca, la in BETWEEN:
        for pb, cb, lb in BETWEEN:
            if pa == pb:
                continue
            rows.append({"discovery": pa, "disc_contrast": ca, "disc_phase": la, "replication": pb,
                         "rep_contrast": cb, "rep_phase": lb, **agree(X[(pa, ca)], X[(pb, cb)], B, rng)})
        print(pa, ca, "between done", flush=True)
    pd.DataFrame(rows).to_csv(HERE / "p7_between.tsv", sep="\t", index=False)
    keys = [(p, c) for p, c, _ in BETWEEN] + [(p, c) for p in WITHIN for c in ("baseline_to_end_all3", "baseline_to_stable", "end_to_stable")]
    json.dump({"fingerprint": fingerprint(keys), "S": S, "B": B, "seed": SEED + 7, "universe_genes": len(uni)},
              open(HERE / "p7.meta.json", "w"), indent=1)


if __name__ == "__main__":
    main()
