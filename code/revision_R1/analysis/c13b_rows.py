#!/usr/bin/env python3
"""Revision R1, rows asked for in C13 item 7 (2026-12-10). Deterministic. Output: c13b_rows.json
1. Chance level for the obesity-direction shares (P15): with p_A = share of the changed features (with a
   reference) that rose and p_B = share of reference features with a positive BMI association, the share expected
   to move opposite by chance is p_A (1 - p_B) + (1 - p_A) p_B. Sets rebuilt exactly as in p9_p15_proteome.py
   (imported, not copied). Also the fatty-acid split restricted to core genes that FELL (K08 must-fix 1).
2. Opposition of the transient genes on independent participants: for the 397 + 747 genes of p17_input_genes.tsv,
   the share whose baseline -> end-of-diet change has the opposite sign to their end -> later change, with the
   end-of-diet change taken from (a) GSE141221 participants NOT in the three-visit set, (b) the other cohort.
3. Attrition (R1.4): correlation with the bypass response at 2 y of the end-of-diet change in the full cohort,
   in the three-visit subset and in the participants without a third visit.
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh, load_diff, panel_stats

out = {}
# ---- 1
import p9_p15_proteome as P  # noqa: E402  (re-runs P9/P15 and rewrites its three outputs unchanged)
ch = []
for k, (d, t) in P.PAN.items():
    s = t[(t.q < 0.05) & t.index.isin(P.ax.index)]; pa = float((s.z > 0).mean()); pb = float((P.ax.bmi_beta > 0).mean())
    ch.append({"set": f"plasma, {k}", "n": len(s), "p_A_rose": pa, "p_B_reference_positive": pb, "chance_opposite": pa * (1 - pb) + (1 - pa) * pb})
pbg = float((P.g.bmi_beta > 0).mean())
for lab, sgn in (("adipose core genes", pd.Series(np.where(P.core.direction == "up", 1, -1), index=P.core.index)), ("adipose, changed 2 y after bypass", np.sign(P.by.mean_change))):
    s = sgn[sgn.index.isin(P.g.index)]; pa = float((s > 0).mean())
    ch.append({"set": lab, "n": len(s), "p_A_rose": pa, "p_B_reference_positive": pbg, "chance_opposite": pa * (1 - pbg) + (1 - pa) * pbg})
out["p15_chance"] = ch
c = P.core[P.core.index.isin(P.fa)]; fell = c[c.direction == "down"]; ref = fell[fell.index.isin(P.g.index)]
opp = np.sign(P.g.bmi_beta.reindex(ref.index)) > 0  # fell during the diet; opposite to BMI = higher with higher BMI
out["p15_fatty_acid_fell"] = {"core_fa_genes": len(c), "fell": len(fell), "rose": int((c.direction == "up").sum()), "fell_with_reference": len(ref),
                              "fell_opposite_to_bmi": int(opp.sum()), "fell_with_bmi": int((~opp).sum())}

# ---- 2 and 3
inp = pd.read_csv(HERE / "p17_input_genes.tsv", sep="\t"); print(inp.columns.tolist(), len(inp))
E = {p: load_diff(p, "baseline_to_end") for p in ("gse141221_adipose", "gse77962_adipose")}
E3 = {p: load_diff(p, "baseline_to_end_all3") for p in E}
BY = load_diff("gse199063_adipose", "baseline_to_end")
out["attrition"] = {}; out["opposition_independent"] = {}
for p in E:
    rest = E[p].drop(columns=[x for x in E3[p].columns if x in E[p].columns])
    assert not set(rest.columns) & set(E3[p].columns)
    U = pd.Index(pd.read_csv(HERE / "p12_universe.txt")["gene"]); db = panel_stats(BY.loc[U].to_numpy(float))[0]
    rho = lambda D: float(stats.spearmanr(panel_stats(D.loc[U].to_numpy(float))[0], db)[0])
    out["attrition"][p] = {"n_full": E[p].shape[1], "n_three_visits": E3[p].shape[1], "n_without_third_visit": rest.shape[1], "genes": len(U),
                           "rho_bypass_full": rho(E[p]), "rho_bypass_three_visits": rho(E3[p]), "rho_bypass_without_third_visit": rho(rest) if rest.shape[1] >= 10 else None}
    out["opposition_independent"][f"{p}_without_third_visit"] = rest
dirc = [x for x in inp.columns if "set" in x or "direction" in x][0]
res = {}
for lab, D in (("gse141221, participants without a third visit", out["opposition_independent"]["gse141221_adipose_without_third_visit"]),
               ("gse77962, all participants (other cohort for gse141221's late change)", E["gse77962_adipose"]), ("gse141221, all participants (other cohort for gse77962's late change)", E["gse141221_adipose"])):
    m = D.mean(axis=1)
    for s in sorted(inp[dirc].unique()):
        gset = inp.gene[inp[dirc] == s]; gset = gset[gset.isin(m.index)]; want = -1 if "up" in s else 1  # up after the diet -> fell during it
        res[f"{lab} | {s}"] = {"genes": len(gset), "share_opposite_during_diet": float((np.sign(m.loc[gset]) == want).mean()), "n": D.shape[1]}
out["opposition_independent"] = res
json.dump(out, open(HERE / "c13b_rows.json", "w"), indent=1); print(json.dumps(out, indent=1))
