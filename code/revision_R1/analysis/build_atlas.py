#!/usr/bin/env python3
"""Revision R1, P1 (registry), P11 (atlas long table), P5 (per-layer summaries).
REGISTRY: 03_ledger/REGISTRY.tsv, one row per panel and comparison, built from MEMBERSHIP_44_panels.tsv (set,
rules, identity screen) plus the effect-table source. To add a panel: add its row to the membership table and one
effect table (feature, effect, se, p, n); nothing else changes.
ATLAS: atlas/<panel>__<comparison>.parquet, one file per registry row (resumable: existing files are skipped),
columns feature, effect, se, n, p, q (BH from p inside the panel), d (standardized effect: effect / SD of change
for rebuilt panels; z / sqrt(n) for published tables with an SE; empty otherwise), plus the registry columns.
Sources: 'rebuilt' = participant-level tables of this revision (effects/, effects_meth/); 'published' = the
source's summary table as used in v12; Yousri uses the source's paired t (P8'). 'not used' rows are left out.
P5 (plan v2/v3, within tissue and design, never across): for each group of primary panels, over features measured
in all of them: (i) signed summary = mean d across panels; (ii) magnitude = mean |d|; (iii) direction consistency
= share of panels with the sign of (i). Reported: Spearman of |i| with (ii); share of features with every panel
in one direction; features changed (FDR < 0.05) in opposite directions in two panels. With two to four panels a
random-effects pooled interval is not informative and is not reported (departure from P5 v1, per v2 (b)).
P5 (c): share of features whose rank-normal score has the opposite sign to the native effect, per primary panel
and EMPEROR, overall and among |z| < 1.
Output: p5_groups.tsv, p5_signcheck.tsv, p5_adipose_diet_genes.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from replib import HERE, bh

ROOT = HERE.parents[2]; LED = HERE.parent / "03_ledger"; AT = HERE / "atlas"; AT.mkdir(exist_ok=True)
mem = pd.read_csv(LED / "MEMBERSHIP_44_panels.tsv", sep="\t")
man = pd.read_csv(ROOT / "signature-pivot" / "results" / "panel_manifest_full.tsv", sep="\t").drop_duplicates("panel").set_index("panel")
REB = {"liver_table (GSE83452)": ("gse83452_liver", {"baseline_to_end": "baseline to post (both routes)", "baseline_to_end_diet": "diet route", "baseline_to_end_surgery": "surgery route"}),
       "adipose_table (GSE84046)": ("gse84046_adipose", {"baseline_to_end": "baseline to end of diet"}),
       "gse141221_adipose_table": ("gse141221_adipose", {"baseline_to_end": "baseline to end of diet", "baseline_to_stable": "baseline to later visit", "end_to_stable": "end of diet to later visit"}),
       "gse43471_adipose_table": ("gse43471_adipose", {"baseline_to_end": "baseline to month 6"}),
       "gse77962_adipose_diet_table": ("gse77962_adipose", {"baseline_to_end": "baseline to end of diet", "baseline_to_stable": "baseline to stable weight", "end_to_stable": "end of diet to stable weight"}),
       "gse199063_adipose_table": ("gse199063_adipose", {"baseline_to_end": "baseline to 2 years", "baseline_to_year5": "baseline to 5 years", "year2_to_year5": "2 to 5 years"}),
       "gse70529_adipose_dose_table": ("gse70529_adipose", {"baseline_to_end": "baseline to stable weight (about 10 months)"})}
METH = {"directplus": "directplus", "central_emtab8956": "central_rule_f", "drift2": "drift2", "leipzig": "leipzig"}


def std_cols(t, n):
    t = t.copy(); t["n"] = t.get("n", n)
    if "p" in t and t.p.notna().any():
        ok = t.p.notna(); t.loc[ok, "q"] = bh(t.loc[ok, "p"].to_numpy(float))
    else:
        t["p"] = np.nan; t["q"] = t.get("q_source", np.nan)
    for c in ("se", "d"):
        if c not in t:
            t[c] = np.nan
    return t[["feature", "effect", "se", "n", "p", "q", "d"]]


def yousri(col):
    x = pd.read_excel(ROOT / "data" / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None).iloc[3:, :18]
    x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]; assert len(x) == 1297
    n, t, p = (pd.to_numeric(x[col + k]).to_numpy(float) for k in range(3))
    return pd.DataFrame({"feature": x[0].astype(str).values, "effect": t / np.sqrt(n), "n": n, "p": p, "d": t / np.sqrt(n)})


reg = []
for _, r in mem.iterrows():
    if r["set"] == "not used":
        continue
    base = {"panel": r.panel, "layer": r.layer, "tissue": r.tissue, "intervention": r.intervention, "set": r["set"], "identity_screened": r.g == "P", "b_scope": r.b_scope}
    jobs = []
    if r.panel in REB:
        p, cs = REB[r.panel]
        for c, lab in cs.items():
            def ld(p=p, c=c):
                t = pd.read_csv(HERE / "effects" / f"{p}__{c}.tsv", sep="\t").rename(columns={"gene": "feature", "mean_change": "effect"}); t["d"] = t.effect / t.sd_change; return t
            jobs.append((c, lab, "rebuilt", "log2 expression change", ld, None))
    elif r.panel in METH:
        def ld(f=METH[r.panel]):
            t = pd.read_csv(HERE / "effects_meth" / f"{f}.tsv", sep="\t").rename(columns={"cpg": "feature", "mean_change": "effect"})
            t["se"] = t.sd_change / np.sqrt(t.n); t["d"] = t.effect / t.sd_change; return t
        jobs.append(("baseline_to_post", "baseline to post", "rebuilt", "change in beta value", ld, None))
    elif r.panel.startswith("yousri"):
        jobs.append(("baseline_to_post", "baseline to 12 years" if "12" in r.panel else "baseline to 2 years", "published", "standardized within-person change (paired t / sqrt N)", lambda c=(9 if "12" in r.panel else 12): yousri(c), None))
    else:
        m = man.loc[r.panel]
        def ld(m=m, n=r.n_analysed):
            t = pd.read_csv(ROOT / m.path, sep="\t"); t = t.rename(columns={t.columns[0]: "feature", m.eff_col: "effect"})
            t = t.rename(columns={k: v for k, v in (("rev_se", "se"), ("rev_p", "p"), ("q", "q_source"), ("rev_q", "q_source")) if k in t and v not in t})
            if "se" in t:
                t["d"] = (t.effect / t.se) / np.sqrt(n)
            return t.dropna(subset=["effect"])
        jobs.append(("baseline_to_post", "as published", "published", "source units", ld, r.n_analysed))
    for c, lab, src, unit, ld, n in jobs:
        f = AT / f"{r.panel.split(' ')[0]}__{c}.parquet"
        if not f.exists():
            t = std_cols(ld(), n); assert t.feature.notna().all()
            for k, v in base.items():
                t[k] = v
            t["comparison"] = lab; t.to_parquet(f, index=False); print("wrote", f.name, len(t), flush=True)
        t = pd.read_parquet(f, columns=["feature", "n", "q"])
        reg.append({**base, "comparison": lab, "source": src, "effect_unit": unit, "n": int(np.nanmax(t.n)), "features": len(t),
                    "changed_fdr05": int((t.q < 0.05).sum()) if t.q.notna().any() else "", "atlas_file": f.name})
pd.DataFrame(reg).to_csv(LED / "REGISTRY.tsv", sep="\t", index=False)

# ---- P5
G = {"adipose transcriptome, diet (4 cohorts)": ["adipose_table__baseline_to_end", "gse141221_adipose_table__baseline_to_end", "gse43471_adipose_table__baseline_to_end", "gse77962_adipose_diet_table__baseline_to_end"],
     "blood methylome, diet or lifestyle (3 cohorts)": ["directplus__baseline_to_post", "central_emtab8956__baseline_to_post", "drift2__baseline_to_post"],
     "plasma proteome, within-person after surgery (2 cohorts)": ["reversal_olink_bbs__baseline_to_post", "yousri_rygb_2yr__baseline_to_post"],
     "plasma proteome, between-arm trials (2 cohorts)": ["reversal_somascan_direct__baseline_to_post", "step_semaglutide_proteome__baseline_to_post"]}
key = lambda t, g: t.assign(feature=t.feature.astype(str)).drop_duplicates("feature", keep=False).set_index("feature")  # K18: no choice by p (no duplicated feature in the P5 groups)
rows = []
for lab, fs in G.items():
    T = [key(pd.read_parquet(AT / f"{f}.parquet"), lab) for f in fs]
    if "proteome" in lab:   # panels are keyed differently (UniProt vs symbol): use the P9 per-protein tables' key instead
        continue
    sh = T[0].index
    for t in T[1:]:
        sh = sh.intersection(t.index)
    d = np.column_stack([t.loc[sh, "d"].to_numpy(float) for t in T]); q = np.column_stack([t.loc[sh, "q"].to_numpy(float) for t in T])
    ok = np.isfinite(d).all(axis=1); d, q, sh = d[ok], q[ok], sh[ok]
    pooled, mag = d.mean(axis=1), np.abs(d).mean(axis=1); cons = (np.sign(d) == np.sign(pooled)[:, None]).mean(axis=1)
    up, dn = ((q < 0.05) & (d > 0)).any(axis=1), ((q < 0.05) & (d < 0)).any(axis=1)
    k = d.shape[1]
    rows.append({"group": lab, "panels": k, "features_in_all": len(sh), "spearman_abs_signed_summary_vs_magnitude": float(stats.spearmanr(np.abs(pooled), mag)[0]),
                 "share_all_panels_one_direction": float((cons == 1).mean()), "expected_by_chance": 2 * 0.5 ** k,
                 "changed_in_at_least_one": int((up | dn).sum()), "changed_in_opposite_directions": int((up & dn).sum()),
                 "median_direction_consistency": float(np.median(cons))})
    if lab.startswith("adipose"):
        pd.DataFrame({"gene": sh, "signed_summary": pooled, "magnitude": mag, "direction_consistency": cons}).to_csv(HERE / "p5_adipose_diet_genes.tsv", sep="\t", index=False)
pd.DataFrame(rows).to_csv(HERE / "p5_groups.tsv", sep="\t", index=False)
sc = []
R = pd.DataFrame(reg)
for _, r in R[(R["set"].str.startswith("primary") & R.comparison.isin(["baseline to end of diet", "baseline to month 6", "baseline to 2 years", "baseline to post (both routes)", "baseline to post", "as published"])) | (R.panel == "reversal_emperor")].iterrows():
    t = pd.read_parquet(AT / r.atlas_file, columns=["effect", "se"]); e = t.effect.to_numpy(float)
    ri = stats.norm.ppf((stats.rankdata(e) - 0.5) / len(e)); flip = np.sign(ri) != np.sign(e)
    z = e / t.se.to_numpy(float); small = np.abs(z) < 1
    sc.append({"panel": r.panel, "features": len(e), "share_sign_differs": float(flip.mean()), "share_sign_differs_abs_z_below_1": float(flip[small].mean()) if np.isfinite(z).any() and small.any() else np.nan,
               "median_native_effect": float(np.median(e))})
pd.DataFrame(sc).to_csv(HERE / "p5_signcheck.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(R.groupby(["set", "layer"]).size().to_string()); print(pd.DataFrame(rows).round(3).T.to_string()); print(pd.DataFrame(sc).round(3).to_string())
