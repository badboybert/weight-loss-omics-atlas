#!/usr/bin/env python3
"""Revision R1, P6 main model after D31 (2026-12-10): adds rank-normal between-person SD of baseline expression
as a covariate. D31 was decided AFTER the first results (p6_annotation.py, expression only) were seen.
Original header follows. Revision R1, P6 (as trimmed in plan v3): do gene annotations predict how strongly a gene responds?
Panels: the four adipose diet cohorts, adipose 2 y after bypass, liver (both routes). One model per panel:
  outcome   rank-normal |standardized change| of the gene (SD units)
  covariate rank-normal baseline mean expression (measurability)
  annotations (all in one model): LOEUF, tissue-specificity tau, log(1 + GWAS associations) as z-scores (missing
            -> mean, with a missing indicator); druggable, secreted, membrane, enzyme, transcription factor, kinase,
            member of the cis-eQTL gene list as 0/1
  scale reference: 'changed in other cohorts' = FDR < 0.05 with one sign in at least two of the OTHER diet cohorts
            (for bypass and liver: a P13 core gene). Independent participants by construction. (Plan v2 named a
            core from a held-out half of participants; leaving the cohort out gives the same independence with
            the full cohorts.)
Per-panel 95% CI: estimate +/- 1.96 SD over B participant-bootstrap refits (genes are never resampled).
Across panels: mean of the six coefficients, 95% CI of the mean and 95% prediction interval for a new panel
(t, 5 df). No equivalence verdict.
Output: p6_per_panel.tsv, p6_summary.tsv. Checkpointed per panel in p6_boot/.
"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, SEED, load_diff, panel_stats

B = 200
F = HERE.parents[1] / "data" / "features"
PAN = [("gse84046_adipose", "baseline_to_end"), ("gse141221_adipose", "baseline_to_end"), ("gse43471_adipose", "baseline_to_end"),
       ("gse77962_adipose", "baseline_to_end"), ("gse199063_adipose", "baseline_to_end"), ("gse83452_liver", "baseline_to_end")]
DIET = [p for p, _ in PAN[:4]]
rint = lambda v: stats.norm.ppf((stats.rankdata(v) - 0.5) / len(v))
rd = lambda f: pd.read_csv(F / f, sep="\t").drop_duplicates("gene").set_index("gene")
lo, tau, dis, dr, fc, loc = rd("loeuf.tsv"), rd("tissue_tau.tsv"), rd("disease_assoc.tsv"), rd("druggability.tsv"), pd.read_csv(HERE / "functional_class_rebuilt.tsv", sep="\t", keep_default_na=False).set_index("gene"), rd("transcriptome_local.tsv")  # D46: functional classes rebuilt from UniProt by build_functional_class.py
core = set(pd.read_csv(HERE / "p13_core_genes.tsv", sep="\t")["gene"])
DIFF = {p: load_diff(p, c) for p, c in PAN}
SIG = {}
for p in DIET:
    d, _, q = panel_stats(DIFF[p].to_numpy(float)); SIG[p] = pd.Series(np.where(q < 0.05, np.sign(d), 0), index=DIFF[p].index)


def design(p):
    g = DIFF[p].index
    ex = pd.read_parquet(HERE / "panels" / f"{p}.expr.parquet"); sm = pd.read_csv(HERE / "panels" / f"{p}.samples.tsv", sep="\t")
    X = pd.DataFrame(index=g); bl = ex.loc[g, sm[sm.visit == "baseline"]["sample"].tolist()]
    X["baseline_expression"] = rint(bl.mean(axis=1).to_numpy()); X["baseline_between_person_sd"] = rint(bl.std(axis=1, ddof=1).to_numpy())
    for nm, s in (("LOEUF", lo["loeuf"]), ("tissue_specificity_tau", tau["tau"]), ("log_gwas_associations", np.log1p(dis["n_gwas_assoc"]))):
        v = s.reindex(g).astype(float); X[nm + "_missing"] = v.isna().astype(float); v = v.fillna(v.mean()); X[nm] = (v - v.mean()) / v.std()
    X["druggable"] = dr["druggable"].reindex(g).fillna(0).astype(float).to_numpy()
    for c in ("is_secreted", "is_membrane", "is_enzyme", "is_tf", "is_kinase"):
        X[c] = fc[c].reindex(g).fillna(0).astype(float).to_numpy()
    # the local file lists 1,432 genes with a mapped cis-eQTL signal; absent genes are 0 (checker c12)
    X["in_cis_eqtl_gene_list"] = loc["has_eqtl"].reindex(g).fillna(0).astype(float).to_numpy()
    # genetic support (causal_any) is carried by 7-9 genes per panel: not estimable, left out (checker c12)
    if p in DIET:
        o = pd.concat([SIG[q].reindex(g).fillna(0) for q in DIET if q != p], axis=1)
        X["changed_in_other_cohorts"] = (((o == 1).sum(axis=1) >= 2) | ((o == -1).sum(axis=1) >= 2)).astype(float)
    else:
        X["changed_in_other_cohorts"] = g.isin(core).astype(float)
    X = X.loc[:, X.std() > 0]; X.insert(0, "intercept", 1.0)
    return X


def fit(Xm, D):
    return np.linalg.lstsq(Xm, rint(np.abs(panel_stats(D)[0])), rcond=None)[0]


(HERE / "p6v2_boot").mkdir(exist_ok=True); rows = []
for k, (p, c) in enumerate(PAN):
    X = design(p); Xm = X.to_numpy(float); D = DIFF[p].to_numpy(float); n = D.shape[1]
    est = fit(Xm, D); f = HERE / "p6v2_boot" / f"{p}.npy"
    if f.exists():
        bt = np.load(f)
    else:
        rng = np.random.default_rng(SEED + 650 + k); bt = np.array([fit(Xm, D[:, rng.integers(0, n, n)]) for _ in range(B)]); np.save(f, bt)
    sd = bt.std(axis=0, ddof=1)
    for j, nm in enumerate(X.columns):
        if nm != "intercept" and not nm.endswith("_missing"):
            rows.append({"panel": p, "n": n, "genes": len(X), "annotation": nm, "genes_with_annotation": int((X[nm] != 0).sum()) if set(np.unique(X[nm])) <= {0.0, 1.0} else int((X.get(nm + "_missing", pd.Series(0, index=X.index)) == 0).sum()),
                         "coef": est[j], "lo": est[j] - 1.96 * sd[j], "hi": est[j] + 1.96 * sd[j]})
    print(p, "done", flush=True)
t = pd.DataFrame(rows); t.to_csv(HERE / "p6v2_per_panel.tsv", sep="\t", index=False)
s = []
for a, g in t.groupby("annotation", sort=False):
    k = len(g); m = g.coef.mean(); sdv = g.coef.std(ddof=1); tq = stats.t.ppf(0.975, k - 1)
    s.append({"annotation": a, "panels": k, "mean_coef": m, "ci_lo": m - tq * sdv / np.sqrt(k), "ci_hi": m + tq * sdv / np.sqrt(k),
              "pred_lo": m - tq * sdv * np.sqrt(1 + 1 / k), "pred_hi": m + tq * sdv * np.sqrt(1 + 1 / k), "min": g.coef.min(), "max": g.coef.max(),
              "panels_with_ci_excluding_0": int(((g.lo > 0) | (g.hi < 0)).sum()), "panels_positive": int((g.coef > 0).sum())})
pd.DataFrame(s).to_csv(HERE / "p6v2_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(pd.DataFrame(s).round(3).to_string())
