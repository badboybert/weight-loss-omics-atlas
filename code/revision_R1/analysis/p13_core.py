#!/usr/bin/env python3
"""Revision R1, P13: the shared responsive core (definition fixed in the analysis plan before any run).
Core = genes with FDR < 0.05 and the same sign in at least 3 of the 4 diet panels and not FDR < 0.05 in the
opposite direction in any. Universe U4 = genes measured in all four diet panels; BH inside U4.
Reported separately: core genes also FDR < 0.05 with the same sign in the bypass panel (2 y) and in liver
(each inside the genes that panel shares with U4). Pathways: ora.py, up and down sets separately.
Stability: core membership recomputed leaving each panel out (3 of the remaining 3 required, and 2 of 3 shown).
Output: p13_core_genes.tsv, p13_enrichment.tsv, p13.meta.json
"""
import json
import numpy as np, pandas as pd
from replib import HERE, load_diff, panel_stats
from ora import ora

DIET = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose"]
X = {p: load_diff(p, "baseline_to_end") for p in DIET}
U4 = sorted(set.intersection(*[set(x.index) for x in X.values()]))
d = pd.DataFrame(index=U4); q = pd.DataFrame(index=U4)
for p in DIET:
    dd, _, qq = panel_stats(X[p].loc[U4].to_numpy(float)); d[p] = dd; q[p] = qq
sig = q < 0.05
up, dn = (sig & (d > 0)).sum(axis=1), (sig & (d < 0)).sum(axis=1)
core_up, core_dn = (up >= 3) & (dn == 0), (dn >= 3) & (up == 0)
g = pd.DataFrame({"gene": U4, "direction": np.where(core_up, "up", np.where(core_dn, "down", "")), "n_panels_sig_same_sign": np.maximum(up, dn).values})
for p in DIET:
    g[f"d_{p[:9].strip('_')}"] = d[p].values; g[f"q_{p[:9].strip('_')}"] = q[p].values
ext = {}
for lab, (p, c) in {"bypass_2y": ("gse199063_adipose", "baseline_to_end"), "liver": ("gse83452_liver", "baseline_to_end")}.items():
    D = load_diff(p, c); sh = sorted(set(D.index) & set(U4)); dd, _, qq = panel_stats(D.loc[sh].to_numpy(float))
    g[f"d_{lab}"] = pd.Series(dd, index=sh).reindex(U4).values; g[f"q_{lab}"] = pd.Series(qq, index=sh).reindex(U4).values
    c_ = g[g.direction != ""]; s_ = np.sign(c_[f"d_{lab}"]) == np.where(c_.direction == "up", 1, -1)
    meas = c_[f"d_{lab}"].notna()
    ext[lab] = {"core_genes_measured": int(meas.sum()), "same_sign": int((s_ & meas).sum()),
                "same_sign_fdr05": int((s_ & (c_[f"q_{lab}"] < 0.05)).sum()),
                "opposite_sign_fdr05": int((~s_ & meas & (c_[f"q_{lab}"] < 0.05)).sum())}
core = g[g.direction != ""].copy()
core["mean_abs_d"] = core[[c for c in core if c.startswith("d_gse")]].abs().mean(axis=1)
core.sort_values(["direction", "mean_abs_d"], ascending=[True, False]).to_csv(HERE / "p13_core_genes.tsv", sep="\t", index=False)

loo = {}
full = set(core.gene)
for p in DIET:
    rest = [x for x in DIET if x != p]
    u_, d_ = (sig[rest] & (d[rest] > 0)).sum(axis=1), (sig[rest] & (d[rest] < 0)).sum(axis=1)
    all3 = set(d.index[((u_ == 3) | (d_ == 3))]); two = set(d.index[((u_ >= 2) & (d_ == 0)) | ((d_ >= 2) & (u_ == 0))])
    loo[p] = {"core_3_of_3": len(all3), "core_2_of_3": len(two), "share_of_full_core_significant_in_all_remaining_3": len(full & all3) / len(full)}
# what becomes of the core after the diet: sign and FDR at the later visit of the two three-visit cohorts, and
# membership of the shared undone component (p17_input_genes.tsv; run p17_enrichment.py first)
after = {}
und = pd.read_csv(HERE / "p17_input_genes.tsv", sep="	").set_index("gene")["set"]
sgn = pd.Series(np.where(core.direction == "up", 1, -1), index=core.gene)
for p in ("gse141221_adipose", "gse77962_adipose"):
    D = load_diff(p, "baseline_to_stable"); sh = sorted(set(D.index) & set(U4)); dd, _, qq = panel_stats(D.loc[sh].to_numpy(float))
    dd, qq = pd.Series(dd, index=sh).reindex(core.gene), pd.Series(qq, index=sh).reindex(core.gene)
    same = np.sign(dd) == sgn
    after[p] = {"core_genes_measured": int(dd.notna().sum()), "same_sign_later_visit": int(same.sum()),
                "same_sign_fdr05_later_visit": int((same & (qq < 0.05)).sum())}
u = und.reindex(core.gene)
after["in_shared_undone_component"] = {"core_down_then_up_after_diet": int(((sgn == -1) & (u == "up_after_diet")).sum()),
                                       "core_up_then_down_after_diet": int(((sgn == 1) & (u == "down_after_diet")).sum()),
                                       "moving_further_after_diet": int((((sgn == -1) & (u == "down_after_diet")) | ((sgn == 1) & (u == "up_after_diet"))).sum())}
t, info = ora(U4, {"core_up": set(core.gene[core.direction == "up"]), "core_down": set(core.gene[core.direction == "down"])})
t.to_csv(HERE / "p13_enrichment.tsv", sep="\t", index=False)
meta = {"universe_U4": len(U4), "sig_per_panel": {p: int(sig[p].sum()) for p in DIET},
        "core": {"total": len(core), "up": int(core_up.sum()), "down": int(core_dn.sum()),
                 "in_all_4": int((core.n_panels_sig_same_sign == 4).sum())},
        "any_3_but_opposite_in_fourth": int((((up >= 3) & (dn > 0)) | ((dn >= 3) & (up > 0))).sum()),
        "external": ext, "after_the_diet": after, "leave_one_out": loo, "libraries": info,
        "terms_fdr05": {f"{a}|{b}": int(n) for (a, b), n in t[t.fdr < 0.05].groupby(["library", "direction"]).size().items()}}
json.dump(meta, open(HERE / "p13.meta.json", "w"), indent=1)
print(json.dumps(meta, indent=1))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 75)
for (a, b), x in t[t.fdr < 0.05].groupby(["library", "direction"]):
    print("\n==", a, b, len(x)); print(x.head(10)[["term", "term_genes_in_U12", "overlap", "fold", "fdr"]].to_string(index=False))
print(core.sort_values("mean_abs_d", ascending=False).groupby("direction").head(15)[["gene", "direction", "n_panels_sig_same_sign", "mean_abs_d"]].to_string(index=False))
