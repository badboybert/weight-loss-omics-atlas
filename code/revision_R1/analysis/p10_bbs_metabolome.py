#!/usr/bin/env python3
"""Revision R1, P10: By-Band-Sleeve metabolome, published estimates (Sunderland 2026, PLoS Med, PMID 42981445,
S2 Table, Model 1 (BBS)) against the preprint table used in v12 (data/metabolome/bbs_reversal_metabolon.tsv,
952 Metabolon metabolites). Matched on the metabolite label (exact, then case-insensitive).
Reported: matched metabolites, Spearman and Pearson of the estimates, share with the same sign, changed at
BH FDR < 0.05 in each (BH recomputed from p over the matched Metabolon set and, for the published table, also the
source's own FDR), and the metabolites whose call differs.
Outputs: p10_bbs_metabolome.tsv (per metabolite), p10.json, and
effects_published/bbs_metabolon_sunderland2026.tsv (feature, effect, se, p, n; the table to use from now on).
"""
import json
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh

M = HERE.parents[2] / "data" / "metabolome"
x = pd.read_excel(M / "sunderland2026_supp" / "files" / "pmed.1005290.s002.xlsx", header=8)
assert list(x.columns[:9]) == ["label", "replicates", "platform", "pathway_group", "bbs_estimate", "bbs_se", "bbs_p", "bbs_p_fdr", "bbs_n"]
pub = x[x.platform == "metabolon"].dropna(subset=["bbs_estimate"]).copy(); assert pub.label.is_unique
old = pd.read_csv(M / "bbs_reversal_metabolon.tsv", sep="\t"); assert old.mark_id.is_unique
pub["k"] = pub.label.str.strip(); old["k"] = old.mark_id.str.strip()
m = old.merge(pub, on="k", how="inner")
left = old[~old.k.isin(m.k)]
if len(left):
    p2 = pub.assign(k2=pub.k.str.lower()).drop_duplicates("k2"); m2 = left.assign(k2=left.k.str.lower()).merge(p2.drop(columns="k"), on="k2", how="inner").drop(columns="k2")
    m = pd.concat([m, m2], ignore_index=True)
m["q_old"] = bh(m.rev_p.to_numpy(float)); m["q_new"] = bh(m.bbs_p.to_numpy(float))
m["same_sign"] = np.sign(m.rev_beta) == np.sign(m.bbs_estimate)
m["call_old"], m["call_new"] = m.q_old < 0.05, m.q_new < 0.05
m[["mark_id", "pathway_group", "rev_beta", "rev_se", "rev_p", "q_old", "bbs_estimate", "bbs_se", "bbs_p", "q_new", "bbs_p_fdr", "bbs_n", "same_sign", "call_old", "call_new"]].to_csv(HERE / "p10_bbs_metabolome.tsv", sep="\t", index=False)
(HERE / "effects_published").mkdir(exist_ok=True)
pub.rename(columns={"label": "feature", "bbs_estimate": "effect", "bbs_se": "se", "bbs_p": "p", "bbs_n": "n"})[["feature", "pathway_group", "effect", "se", "p", "n"]].to_csv(HERE / "effects_published" / "bbs_metabolon_sunderland2026.tsv", sep="\t", index=False)
res = {"preprint_metabolon": len(old), "published_metabolon": len(pub), "matched": len(m), "preprint_not_in_published": sorted(set(old.k) - set(m.k))[:40],
       "published_n_samples": sorted(pub.bbs_n.dropna().astype(int).unique().tolist())[:6], "spearman": float(stats.spearmanr(m.rev_beta, m.bbs_estimate)[0]),
       "pearson": float(np.corrcoef(m.rev_beta, m.bbs_estimate)[0, 1]), "max_abs_difference": float((m.rev_beta - m.bbs_estimate).abs().max()),
       "median_abs_difference": float((m.rev_beta - m.bbs_estimate).abs().median()), "same_sign": float(m.same_sign.mean()),
       "changed_fdr05_preprint": int(m.call_old.sum()), "changed_fdr05_published": int(m.call_new.sum()), "changed_in_both_same_sign": int((m.call_old & m.call_new & m.same_sign).sum()),
       "changed_only_preprint": int((m.call_old & ~m.call_new).sum()), "changed_only_published": int((~m.call_old & m.call_new).sum()),
       "changed_in_both_opposite_sign": int((m.call_old & m.call_new & ~m.same_sign).sum()),
       "published_changed_by_source_fdr_all_metabolon": int((pub.bbs_p_fdr < 0.05).sum())}
json.dump(res, open(HERE / "p10.json", "w"), indent=1); print(json.dumps(res, indent=1))
