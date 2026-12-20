#!/usr/bin/env python
"""Revision R1, Figs 1 and 3-7 (D40): plot data read from the CHECKED result files; per-gene values come from
replib.load_diff / panel_stats (the functions that made the results). Spec: FIGURE_LEGENDS_draft3.md.
Outputs 05_figures/data/fig*.tsv and figs_facts.json; asserts printed counts against 03_ledger/NUMBERS.tsv."""
import json, sys, numpy as np, pandas as pd
from pathlib import Path
R1 = Path(__file__).resolve().parents[1]; A = R1 / "04_analysis"; O = R1 / "05_figures" / "data"; sys.path.insert(0, str(A))
from replib import load_diff, panel_stats, bh
ROOT = R1.parents[1]; PR = ROOT / "data" / "proteome"
S = pd.read_csv(R1 / "03_ledger" / "NUMBERS.tsv", sep="\t").set_index("key").value; F = {}
NAME = {"gse141221_adipose": "DiOGenes", "gse77962_adipose": "Vink", "gse43471_adipose": "Campbell", "gse84046_adipose": "Van Bussel", "gse199063_adipose": "Kerr"}
def tsv(df, name): df.to_csv(O / name, sep="\t", index=False)

# ---------- Fig. 3
w = pd.read_csv(A / "p7_extra_within_ci.tsv", sep="\t"); w = w[w.statistic == "retained"].copy(); assert len(w) == 2
w["cohort"] = w.panel.map(NAME); w["label"] = ["DiOGenes (n = 107)\n26 weeks after the diet", "Vink (n = 46)\n4 weeks at stable weight"]
assert list(w.n) == [107, 46]; tsv(w[["cohort", "label", "n", "estimate", "lo", "hi"]], "fig3a.tsv")
l = pd.read_csv(A / "p7_lipogenesis_effects.tsv", sep="\t"); l = l[l.gene != "LEP"].copy()
VIS = {("gse141221_adipose", "baseline_to_end_all3"): ("DiOGenes", "End of diet"), ("gse141221_adipose", "baseline_to_stable"): ("DiOGenes", "Later visit"),
       ("gse77962_adipose", "baseline_to_end_all3"): ("Vink", "End of diet"), ("gse77962_adipose", "baseline_to_stable"): ("Vink", "Later visit"),
       ("gse199063_adipose", "baseline_to_end"): ("Kerr, gastric bypass", "2 years"), ("gse199063_adipose", "baseline_to_year5"): ("Kerr, gastric bypass", "5 years")}
l["k"] = list(zip(l.panel, l.contrast)); l = l[l.k.isin(VIS)].copy(); l["cohort"] = l.k.map(lambda k: VIS[k][0]); l["visit"] = l.k.map(lambda k: VIS[k][1])
assert len(l) == 30 and set(l.gene) == {"ACLY", "ACACA", "FASN", "ELOVL6", "SCD"}
F["fig3b_n"] = {f"{c}|{v}": int(n) for (c, v), n in l.groupby(["cohort", "visit"]).n.first().items()}
assert F["fig3b_n"]["Kerr, gastric bypass|2 years"] == 49 and F["fig3b_n"]["Kerr, gastric bypass|5 years"] == 36
tsv(l[["cohort", "visit", "n", "gene", "mean_log2_change", "lo", "hi"]], "fig3b.tsv")
b = pd.read_csv(A / "p7_between.tsv", sep="\t"); b = b[(b.replication == "gse199063_adipose") & (b.rep_contrast == "baseline_to_end")]
ROWS = [("gse141221_adipose", "baseline_to_end_all3", "DiOGenes", "End of diet"), ("gse141221_adipose", "baseline_to_stable", "DiOGenes", "Later visit"),
        ("gse77962_adipose", "baseline_to_end_all3", "Vink", "End of diet"), ("gse77962_adipose", "baseline_to_stable", "Vink", "Later visit"),
        ("gse84046_adipose", "baseline_to_end", "Van Bussel", "End of diet"), ("gse43471_adipose", "baseline_to_end", "Campbell", "During the program")]
rows = []
for p, c, nm, ph in ROWS:
    r = b[(b.discovery == p) & (b.disc_contrast == c)]; assert len(r) == 1, (p, c, len(r)); r = r.iloc[0]
    rows.append({"cohort": nm, "phase": ph, "n": int(r.n_disc), "rho": r.rho, "lo": r.rho_lo, "hi": r.rho_hi, "n_genes": int(r.n_genes)})
k10 = json.load(open(A / "k10_rows.json")); g = k10["gse70529_vs_bypass_2y"]
rows.append({"cohort": "Magkos", "phase": "Stable weight, about 10 months", "n": 9, "rho": g["rho"], "lo": g["lo"], "hi": g["hi"], "n_genes": 11229})
c3 = pd.DataFrame(rows); assert S["k10.interval.gse70529_vs_bypass_2y"].startswith(f"{g['rho']:.2f}") or f"{g['rho']:.2f}" in S["k10.interval.gse70529_vs_bypass_2y"]
tsv(c3, "fig3c.tsv")

# ---------- Fig. 4
p8 = pd.read_csv(A / "p8_summary.tsv", sep="\t").set_index("statistic")
a4 = pd.DataFrame([{"label": "2 years in one half,\n5 years in the other", "estimate": p8.estimate["rho_2y_5y"], "lo": p8.lo["rho_2y_5y"], "hi": p8.hi["rho_2y_5y"]},
                   {"label": "2 years in each half\n(reference)", "estimate": p8.estimate["rho_2y_2y"], "lo": p8.lo["rho_2y_2y"], "hi": p8.hi["rho_2y_2y"]}]); tsv(a4, "fig4a.tsv")
x = pd.read_excel(PR / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None).iloc[3:, :18]
x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]; assert len(x) == 1297
num = lambda c: pd.to_numeric(x[c]).to_numpy(float)
y = pd.DataFrame({"protein": x[0].astype(str).values, "t_2y": num(13), "p_2y": num(14), "t_late": num(16), "p_late": num(17)})
y["q_2y"] = bh(y.p_2y.to_numpy()); y["q_late"] = bh(y.p_late.to_numpy()); y = y[y.q_2y < 0.05].copy()
y["late"] = np.where(y.q_late >= 0.05, "No change between 2 and 12 years", np.where(np.sign(y.t_late) != np.sign(y.t_2y), "Moved back", "Moved further"))
yj = json.load(open(A / "p8_yousri.json")); F["fig4b"] = y.late.value_counts().to_dict(); F["fig4b"]["n"] = len(y)
assert len(y) == yj["fdr05_2y"] == 866 and F["fig4b"]["Moved back"] == yj["of_fdr05_2y"]["late_change_opposes_fdr05"] == 310 and F["fig4b"]["Moved further"] == yj["of_fdr05_2y"]["late_change_continues_fdr05"] == 236
tsv(y[["protein", "t_2y", "t_late", "late"]], "fig4b.tsv")

# ---------- Fig. 5
UNI = sorted(set.intersection(*[set(load_diff(p, "baseline_to_end").index) for p in NAME])); assert len(UNI) == 11475
def dq(panel, contrast, genes=None):
    D = load_diff(panel, contrast); D = D.loc[genes] if genes is not None else D; d, p, q = panel_stats(D.to_numpy(float)); return pd.DataFrame({"gene": D.index, "d": d, "q": q}), D.shape[1]
(lc, n1), (vl, n2) = dq("gse77962_adipose", "baseline_to_end_LCD", UNI), dq("gse77962_adipose", "baseline_to_end_VLCD", UNI); assert n1 == n2 == 24
a5 = pd.DataFrame({"gene": lc.gene, "d_lcd": lc.d, "d_vlcd": vl.d, "changed": np.where((lc.q < 0.05) & (vl.q < 0.05), "Both arms", np.where(lc.q < 0.05, "Low-calorie only", np.where(vl.q < 0.05, "Very-low-calorie only", "Neither")))})
F["fig5a"] = {"lcd_fdr05": int((lc.q < 0.05).sum()), "vlcd_fdr05": int((vl.q < 0.05).sum()), "counts": a5.changed.value_counts().to_dict(), **{k: k10["vink_lcd_vs_vlcd"][k] for k in ("rho", "lo", "hi")}}
assert S["c13.vink.arm.LCD"].startswith(f"{F['fig5a']['lcd_fdr05']} of 11475") and S["c13.vink.arm.VLCD"].startswith(f"{F['fig5a']['vlcd_fdr05']} of 11475")
from scipy import stats
assert abs(stats.spearmanr(a5.d_lcd, a5.d_vlcd)[0] - F["fig5a"]["rho"]) < 1e-9; tsv(a5, "fig5a.tsv")
(di, n1), (su, n2) = dq("gse83452_liver", "baseline_to_end_diet"), dq("gse83452_liver", "baseline_to_end_surgery"); assert (n1, n2) == (28, 25) and (di.gene == su.gene).all()
b5 = pd.DataFrame({"gene": di.gene, "d_diet": di.d, "d_surgery": su.d, "changed": np.where((di.q < 0.05) & (su.q < 0.05), "Both groups", np.where(di.q < 0.05, "Diet only", np.where(su.q < 0.05, "Surgery only", "Neither")))})
pl = pd.read_csv(A / "p2_liver.tsv", sep="\t").iloc[0]; F["fig5b"] = {"genes": len(b5), "diet_fdr05": int((di.q < 0.05).sum()), "surgery_fdr05": int((su.q < 0.05).sum()), "rho": float(pl.rho), "lo": float(pl.rho_lo), "hi": float(pl.rho_hi), "counts": b5.changed.value_counts().to_dict()}
assert abs(stats.spearmanr(b5.d_diet, b5.d_surgery)[0] - pl.rho) < 1e-9 and F["fig5b"]["diet_fdr05"] == 11 and F["fig5b"]["surgery_fdr05"] == 4117 and len(b5) == int(pl.n_genes); tsv(b5, "fig5b.tsv")

# ---------- Fig. 6 (one assay per protein, as p9_p15_proteome.py)
def one_per(df):
    df = df.dropna(subset=["UniProt", "z", "p"]).copy(); df["UniProt"] = df["UniProt"].astype(str).str.split(r"[|;, ]+")
    df = df.explode("UniProt"); df = df[df.UniProt.str.match(r"^[A-Z][A-Z0-9]{5,9}$")]
    df = df.drop_duplicates("UniProt", keep=False).set_index("UniProt"); df["q"] = bh(df.p.to_numpy(float)); return df  # K18: a protein with more than one assay in a panel is left out (the published tables are sorted by p, so "first listed" would be smallest p)
t = pd.read_csv(PR / "reversal_olink_bbs.tsv", sep="\t"); t["z"] = t.rev_beta / t.rev_se; bbs = one_per(t.rename(columns={"rev_p": "p"})[["UniProt", "gene", "z", "p"]])
ann = pd.read_excel(PR / "raw" / "yousri_tables_s003.xlsx", sheet_name="Annotation", header=1).set_index("Protein")
yo = one_per(pd.DataFrame({"UniProt": ann["UniProt"].reindex(x[0].astype(str)).values, "gene": ann["EntrezGeneSymbol"].reindex(x[0].astype(str)).values, "z": num(13), "p": num(14)}))
sh = bbs.index.intersection(yo.index); a6 = pd.DataFrame({"uniprot": sh, "gene": bbs.gene.loc[sh].values, "z_bbs": bbs.z.loc[sh].values, "z_yousri": yo.z.loc[sh].values, "changed_bbs": (bbs.q.loc[sh] < 0.05).values})
pp = pd.read_csv(A / "p9_pairs.tsv", sep="\t"); pp = pp[(pp.discovery == "bbs") & (pp.replication == "yousri_2y")].iloc[0]
F["fig6a"] = {"shared": len(a6), "changed_bbs": int(a6.changed_bbs.sum()), "rho": float(stats.spearmanr(a6.z_bbs, a6.z_yousri)[0]), "same_sign": float((np.sign(a6.z_bbs) == np.sign(a6.z_yousri))[a6.changed_bbs].mean())}
assert F["fig6a"]["shared"] == 567 == pp.shared_proteins and F["fig6a"]["changed_bbs"] == 182 == pp.k_discovery_fdr05 and abs(F["fig6a"]["rho"] - pp.rho) < 1e-9 and abs(F["fig6a"]["same_sign"] - pp.same_sign) < 1e-9
tsv(a6, "fig6a.tsv")
d = pd.read_csv(A / "p15_direction.tsv", sep="\t"); LAB = {"bbs": "By-Band-Sleeve\n(surgery, about 3 years)", "yousri_2y": "Yousri\n(bypass, 2 years)", "yousri_12y": "Yousri\n(bypass, 12 years)", "direct": "DiRECT\n(diet, 1 year)", "step1": "STEP 1\n(semaglutide, 68 weeks)"}
d["key"] = d.set.str.extract(r"changed, (\w+) ")[0]; d = d[d.key.isin(LAB)].copy(); assert len(d) == 5
d["label"] = d.key.map(LAB); d["design"] = np.where(d.key.isin(["direct", "step1"]), "Randomized comparison", "Within-person change")
tsv(d[["key", "label", "design", "with_reference", "opposite_to_bmi", "share"]], "fig6b.tsv")

# ---------- Fig. 7a, 7c and Fig. 1a (registry and membership)
r = pd.read_csv(R1 / "03_ledger" / "REGISTRY.tsv", sep="\t"); assert len(r) == 49
FAM = {"liver_table (GSE83452)": "Diet and surgery", "gse43471_adipose_table": "Diet or lifestyle", "gse157585_muscle_table": "Exercise", "gse114763_muscle_detraining": "Exercise"}
def fam(p, i):
    if p in FAM: return FAM[p]
    i = i.lower()
    if any(k in i for k in ("bypass", "bariatric", "sleeve")): return "Bariatric surgery"
    if any(k in i for k in ("semaglutide", "liraglutide", "metformin", "empagliflozin", "dapagliflozin")): return "Drug"
    if any(k in i for k in ("training", "exercise")): return "Exercise"
    if any(k in i for k in ("diet", "kcal", "energy restriction", "weight loss")): return "Diet or lifestyle"
    raise ValueError(i)
r["family"] = [fam(p, i) for p, i in zip(r.panel, r.intervention)]  # the panel's family (Fig. 1a)
CMP = {("liver_table (GSE83452)", "diet route"): "Diet or lifestyle", ("liver_table (GSE83452)", "surgery route"): "Bariatric surgery"}
r["family_cmp"] = [CMP.get((p, c), f) for p, c, f in zip(r.panel, r.comparison, r.family)]  # the comparison's family (Fig. 7a)
assert sum(k in set(zip(r.panel, r.comparison)) for k in CMP) == 2
TIS = {"subcutaneous adipose": "Adipose tissue", "liver": "Liver", "skeletal muscle": "Skeletal muscle", "plasma": "Plasma or serum", "serum": "Plasma or serum"}
BLOOD = {"whole blood", "PBMC", "blood neutrophils", "peripheral white blood cells"}; assert set(r.tissue) <= set(TIS) | BLOOD, set(r.tissue) - set(TIS) - BLOOD
r["tissue_group"] = r.tissue.map(TIS).fillna("Blood"); r["layer"] = r.layer.str.capitalize().replace({"Methylation": "Methylome"})
r["set3"] = r.set.str.split(" ").str[0].str.capitalize() + np.where(r.set.str.startswith("atlas"), " only", "")
r["cohort_key"] = r.panel.replace({"yousri_rygb_12yr": "yousri_rygb_2yr"})
# Fig. 7a shows the ATLAS: the 49 registry comparisons plus the validation trial found by the dated search (C27); Fig. 1a stays the registry
rv = pd.read_csv(R1 / "03_ledger" / "REGISTRY_validation.tsv", sep="\t"); assert len(rv) == 1 and rv.layer[0] == "transcriptome" and rv.tissue[0] == "subcutaneous adipose"
ra = pd.read_csv(R1 / "03_ledger" / "REGISTRY_added.tsv", sep="\t"); assert len(ra) == 6  # six series entered through the add-a-cohort template (D61)
ra7 = pd.DataFrame(dict(layer=ra.layer.str.capitalize().replace({"Methylation": "Methylome"}), tissue_group=ra.tissue.map(TIS), family_cmp=[fam(p, i) if "surgery" in i or "bypass" in i else "Diet or lifestyle" for p, i in zip(ra.panel, ra.intervention)], cohort_key=ra.panel))
assert ra7.tissue_group.notna().all() and ra7.family_cmp.value_counts().to_dict() == {"Bariatric surgery": 4, "Diet or lifestyle": 2}
r7 = pd.concat([r[["layer", "tissue_group", "family_cmp", "cohort_key"]], pd.DataFrame([dict(layer="Transcriptome", tissue_group="Adipose tissue", family_cmp="Diet or lifestyle", cohort_key="schutte")]), ra7], ignore_index=True)
F["fig7a"] = {"comparisons": len(r7), "panels": int(r7.cohort_key.nunique()), "families": r7.family_cmp.value_counts().to_dict(), "registry_comparisons": len(r), "registry_panels": int(r.cohort_key.nunique())}
assert F["fig7a"]["panels"] == 47 and F["fig7a"]["comparisons"] == 56 and F["fig7a"]["registry_panels"] == 40
tsv(r7.groupby(["layer", "tissue_group", "family_cmp"]).size().rename("comparisons").reset_index().rename(columns={"family_cmp": "family"}), "fig7a.tsv")
pan = r.drop_duplicates("cohort_key"); tsv(pan.groupby(["layer", "tissue_group", "family", "set3"]).size().rename("panels").reset_index(), "fig1a.tsv")
F["fig1a"] = {"panels": len(pan), "by_set": pan.set3.value_counts().to_dict()}
g5 = pd.read_csv(A / "p5_groups.tsv", sep="\t"); g5 = g5[g5.group.str.startswith("blood methylome")].iloc[0]
F["fig7c"] = {"cohorts": int(g5.panels), "cpgs": int(g5.features_in_all), "share_one_direction": float(g5.share_all_panels_one_direction), "chance": float(g5.expected_by_chance)}
assert F["fig7c"]["cpgs"] == 730668 and F["fig7c"]["cohorts"] == 3
scd = pd.read_csv(O / "fig7b.tsv", sep="\t"); F["fig7b"] = {"rows": len(scd), "panels": int(scd.panel.nunique())}
json.dump(F, open(O / "figs_facts.json", "w"), indent=1); print(json.dumps(F, indent=1))
