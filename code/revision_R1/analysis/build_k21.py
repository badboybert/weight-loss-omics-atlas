#!/usr/bin/env python3
"""Revision R1, K21 (D61): the series found by the dated search, built for the atlas through the add-a-cohort template.

For each RNA series: expression on a log2 scale (counts -> CPM, or TPM as deposited; a gene is kept if the value is
>= 1 in at least 20% of samples; log2(x + 1); one row per gene symbol, the row with the highest mean), the identity
screen (expression sex at both visits against the label; a person-specific gene profile in which every baseline
sample must match its own follow-up sample best), pairs used and left out, and the two template files:
  06_atlas/incoming/<atlas_id>/cohort_description.tsv   one line
  06_atlas/incoming/<atlas_id>/cohort_table.tsv         feature, effect, se, n, p, d
Also panels/<panel>.expr.parquet, .samples.tsv and effects/<panel>__<contrast>.pairs.tsv, as for the other panels.
P21 hold: nothing here prints or extracts single genes. Usage: python build_k21.py [series ...]; resumable per series.
"""
import gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent; R1 = HERE.parent; RAW = R1.parent / "data" / "k21_series"
INC = R1 / "06_atlas" / "incoming"
YG = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"]
from identity_genes import ID  # the person-specific genes of identity_check.py


def series_matrix(gse):
    rows = {}
    for l in gzip.open(RAW / gse / f"{gse}_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace"):
        if l.startswith("!Sample_"):
            k, *v = l.rstrip("\n").split("\t"); v = [x.strip('"') for x in v]
            if k.startswith("!Sample_characteristics_ch") and ": " in v[0]: k = v[0].split(": ")[0].strip().lower(); v = [x.split(": ", 1)[-1] for x in v]
            rows.setdefault(k, v)
    return pd.DataFrame(rows)


def hgnc_map():
    h = pd.read_csv(R1.parents[1] / "data" / "annotation" / "hgnc_2026-12-11" / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id", "status"])
    h = h[(h.status == "Approved") & h.ensembl_gene_id.notna()]
    return dict(zip(h.ensembl_gene_id, h.symbol))


_SEX = {}; _NOTE = {}


def to_log(x, sym):
    """x: features x samples (counts or TPM). sym: Series feature -> gene symbol (NaN dropped)."""
    x = x.loc[sym.dropna().index]; unit = x / x.sum(axis=0) * 1e6
    s0 = sym.loc[unit.index]; yrows = unit[s0.isin(YG).values]
    if len(yrows) >= 3:  # Y-linked genes are read before the expression filter, which removes them when men are few
        _SEX["y"] = np.log2(yrows.groupby(s0[s0.isin(YG)].values).sum() + 1.0).mean()
    keep = (unit >= 1).sum(axis=1) >= 0.2 * unit.shape[1]
    e = np.log2(unit[keep] + 1.0); s = sym.loc[e.index]
    order = e.mean(axis=1).sort_values(ascending=False).index
    first = s.loc[order].drop_duplicates(keep="first").index
    g = e.loc[first]; g.index = s.loc[first].values; g.index.name = "gene"
    return g.sort_index()


def identity(e, sm):
    """The screen of identity_check.py: a person-specific gene is usable if its sorted values show a gap of at
    least 0.7 log2 units (5% of samples on each side at least); a pair is flagged if two or more usable genes
    switch side between its samples, or if expression sex (mean of Y-linked genes) changes."""
    n = len(sm); lo = max(int(0.05 * n), 2); calls = {}
    for g in [g for g in ID if g in e.index]:
        x = e.loc[g, sm["sample"]].astype(float); v = np.sort(x.to_numpy()); gaps = np.diff(v)[lo - 1: n - lo]
        if len(gaps) and gaps.max() >= 0.7:
            calls[g] = x > v[lo - 1 + int(np.argmax(gaps))] + gaps.max() / 2
    C = pd.DataFrame(calls, index=sm["sample"].values)
    ys = _SEX.get("y"); male = None
    if ys is not None:
        ys = ys.loc[sm["sample"]]; male = (ys > (ys.max() + ys.min()) / 2) if ys.max() - ys.min() > 2 else pd.Series(False, index=ys.index)
    pre = sm[sm.visit == "pre"].set_index("participant")["sample"]; post = sm[sm.visit == "post"].set_index("participant")["sample"]
    out = {}
    for p in [p for p in pre.index if p in post.index]:
        a, b = pre[p], post[p]; sw = C.columns[(C.loc[a] != C.loc[b]).to_numpy()].tolist() if C.shape[1] else []
        r = {"switches": len(sw), "switched_genes": sw}
        if male is not None:
            r["expr_male_pre"], r["expr_male_post"] = bool(male[a]), bool(male[b])
            lab = sm.loc[sm["sample"] == a, "sex"].iloc[0] if "sex" in sm else None
            r["label_male"] = None if lab is None else str(lab).lower().startswith("m")
        out[p] = r
    return out, C.shape[1], (None if male is None else int(male.sum()))


def build(cfg):
    aid, gse = cfg["atlas_id"], cfg["gse"]; panel = cfg["panel"]
    _SEX.clear(); _NOTE.clear(); e, sm = cfg["load"](); assert e.index.is_unique and sm["sample"].is_unique and set(sm["sample"]) <= set(e.columns)
    idn, nid, nmale = identity(e, sm); left = {}
    for p, r in idn.items():
        if r.get("expr_male_pre") is not None and r["expr_male_pre"] != r["expr_male_post"]: left[p] = "expression sex differs between the two visits"
        elif r.get("label_male") is not None and r.get("expr_male_pre") is not None and r["label_male"] != r["expr_male_pre"]: left[p] = "expression sex differs from the recorded sex"
        elif r["switches"] >= 2: left[p] = f"{r['switches']} person-specific genes differ between the two visits ({', '.join(r['switched_genes'])})"
    left.update(cfg.get("leave_out", {}))  # pairs failed by the independent R screen (verify_k21/FINDINGS.md)
    pre = sm[sm.visit == "pre"].set_index("participant")["sample"]; post = sm[sm.visit == "post"].set_index("participant")["sample"]
    unpaired = sorted(set(pre.index) ^ set(post.index))
    use = [p for p in idn if p not in left]
    pairs = pd.DataFrame({"participant": use, "pre": pre.loc[use].values, "post": post.loc[use].values})
    (HERE / "panels").mkdir(exist_ok=True)
    e.to_parquet(HERE / "panels" / f"{panel}.expr.parquet"); sm.to_csv(HERE / "panels" / f"{panel}.samples.tsv", sep="\t", index=False, lineterminator="\n")
    pairs.to_csv(HERE / "effects" / f"{panel}__baseline_to_post.pairs.tsv", sep="\t", index=False, lineterminator="\n")
    D = e[pairs.post].to_numpy(float) - e[pairs.pre].to_numpy(float); n = D.shape[1]
    m = D.mean(axis=1); sd = D.std(axis=1, ddof=1); ok = sd > 0
    t = pd.DataFrame({"feature": e.index[ok], "effect": m[ok], "se": sd[ok] / np.sqrt(n), "n": n, "p": 2 * stats.t.sf(np.abs(m[ok] / sd[ok]) * np.sqrt(n), n - 1), "d": m[ok] / sd[ok]})
    d = INC / aid; d.mkdir(parents=True, exist_ok=True)
    t.to_csv(d / "cohort_table.tsv", sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    fem = sm[sm["sample"].isin(pairs.pre)].sex.str.lower().str.startswith("f") if "sex" in sm else None
    desc = dict(cfg["description"]); desc["n_analyzed"] = n
    if fem is not None: desc["women_pct"] = round(100 * float(fem.mean()))
    desc["analysis_set"] = "atlas only"; desc["reason"] = LABEL
    pd.DataFrame([desc]).to_csv(d / "cohort_description.tsv", sep="\t", index=False, lineterminator="\n")
    rep = {"atlas_id": aid, "gse": gse, "samples": int(len(sm)), "participants_with_both_visits": len(idn), "participants_with_one_visit": unpaired, "pairs_used": n,
           "pairs_left_out": left, "identity_genes_usable": nid, "switch_counts": pd.Series([r["switches"] for r in idn.values()]).value_counts().sort_index().to_dict(),
           "samples_called_male_by_expression": nmale if nmale else "not called: no two-group spread in the Y-linked genes (one sex, or not measured)",
           "genes": int(len(t)), "genes_dropped_zero_variance": int((~ok).sum()), "sex_label_available": "sex" in sm, "notes": cfg.get("notes", []), "loader": dict(_NOTE)}
    json.dump(rep, open(HERE / f"k21_build_{aid}.json", "w"), indent=1); print(json.dumps(rep, indent=1), flush=True)


# ---------------------------------------------------------------- loaders
def load_gse65540():
    x = pd.read_csv(RAW / "GSE65540" / "GSE65540_SAT_processed_counts.txt.gz", sep="\t"); x = x.loc[:, ~x.columns.str.startswith("Unnamed")]
    sym = x["Gene Name"].astype(str); x.index = [f"r{i}" for i in range(len(x))]; sym.index = x.index
    e = to_log(x.drop(columns=["Gene Name", "Ensembl Gene ID"]).astype(float), sym)
    m = series_matrix("GSE65540"); sm = pd.DataFrame({"sample": m["!Sample_title"], "gsm": m["!Sample_geo_accession"], "participant": m["!Sample_title"].str.replace(r"_T\d$", "", regex=True),
                                                     "visit": m["time"].map({"T0": "pre", "T3": "post"}), "procedure": m["type of surgical procedure"], "sex": "female"})
    return e, sm


def load_gse341455():
    x = pd.read_csv(RAW / "GSE341455" / "GSE341455_RNA_rawTPMs.csv.gz", index_col=0); h = hgnc_map()
    sym = pd.Series([h.get(i.split(".")[0], np.nan) for i in x.index], index=x.index)
    m = series_matrix("GSE341455"); lib = m["!Sample_description"].str.replace("Library name: ", "", regex=False)
    x.columns = [c.replace("_R_quant", "") for c in x.columns]; assert set(lib) == set(x.columns), (sorted(set(lib) ^ set(x.columns))[:5])
    e = to_log(x.astype(float), sym)
    sm = pd.DataFrame({"sample": lib, "gsm": m["!Sample_geo_accession"], "participant": m["!Sample_title"].str.extract(r"(Patient\d+)")[0], "visit": m["time point"].map({"Pre-RYGB": "pre", "1yr-Post-RYGB": "post"}), "sex": m["sex"]})
    return e, sm


def load_gse272133():
    x = pd.read_csv(RAW / "GSE272133" / "GSE272133_processed_data_RNASeq.tsv.gz", sep="\t", index_col=0)
    sym = pd.Series([i.split("|", 1)[1] if "|" in i else np.nan for i in x.index], index=x.index)
    sym[sym.str.startswith("ENSG", na=True) | (sym == "")] = np.nan
    e = to_log(x.astype(float), sym); m = series_matrix("GSE272133")
    sm = pd.DataFrame({"sample": m["!Sample_title"], "gsm": m["!Sample_geo_accession"], "participant": m["!Sample_title"].str.replace(r"_w\d+$", "", regex=True),
                       "visit": m["timepoint"].map(lambda v: "pre" if v.startswith("Before") else "post"), "group": m["group"], "sex": m["sex"]})
    return e, sm


def load_gse282733():
    x = pd.read_csv(RAW / "GSE282733" / "GSE282733_SAMS2_count_table.txt.gz", sep="\t", index_col=0); h = hgnc_map()
    sym = pd.Series([h.get(i.split(".")[0], np.nan) for i in x.index], index=x.index)
    e = to_log(x.astype(float), sym); m = series_matrix("GSE282733")
    src = m["!Sample_source_name_ch1"]  # e.g. 017_Pre; the table's columns read Pre_17
    col = src.str.replace(r"^0*(\d+)_(Pre|Post)$", r"\2_\1", regex=True); assert set(col) == set(x.columns), sorted(set(col) ^ set(x.columns))[:6]
    sm = pd.DataFrame({"sample": col, "gsm": m["!Sample_geo_accession"], "participant": "P" + src.str.extract(r"^0*(\d+)_")[0], "visit": src.str.extract(r"_(Pre|Post)$")[0].str.lower()})
    return e, sm


def load_gse158850():
    """Two-colour Agilent 4x44K v2 (GPL13497): log2 ratios against a reference pool, as deposited (loess and
    quantile normalised). Probe -> gene name from the Agilent feature files in the series archive. A probe is kept
    if it has a value in every sample; a gene is represented by its probe with the highest variance is NOT used:
    as for the other arrays the choice must not look at the response, and ratios carry no mean intensity, so the
    probe with the fewest missing values, then the first listed, represents the gene."""
    import tarfile, io
    p2g = {}
    with tarfile.open(RAW / "GSE158850" / "GSE158850_RAW.tar") as tf:
        mem = sorted(m.name for m in tf.getmembers()); m0 = mem[0]  # GenePix result files; ID = Agilent probe name
        lines = gzip.decompress(tf.extractfile(m0).read()).decode("latin-1").split("\n"); h = next(i for i, l in enumerate(lines) if l.startswith('"Block"'))
        cols = [c.strip('"') for c in lines[h].split("\t")]; ip, ig = cols.index("ID"), cols.index("GeneName")
        for l in lines[h + 1:]:
            c = [v.strip('"') for v in l.split("\t")]
            if len(c) > max(ip, ig) and c[ip].startswith("A_"): assert p2g.get(c[ip], c[ig]) == c[ig]; p2g[c[ip]] = c[ig]
    rows = []; hdr = None
    for l in gzip.open(RAW / "GSE158850" / "GSE158850_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace"):
        if l.startswith('"ID_REF"'): hdr = [x.strip('"') for x in l.rstrip("\n").split("\t")]
        elif hdr and not l.startswith("!") and l.strip(): rows.append(l.rstrip("\n").split("\t"))
    x = pd.DataFrame(rows, columns=hdr); x.index = x.pop("ID_REF").str.strip('"'); x = x.apply(pd.to_numeric, errors="coerce")
    hg = pd.read_csv(R1.parents[1] / "data" / "annotation" / "hgnc_2026-12-11" / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["symbol", "status"]); ok = set(hg[hg.status == "Approved"].symbol)
    sym = pd.Series({p: p2g.get(p) for p in x.index}); sym = sym[sym.isin(ok)]
    x = x.loc[sym.index]; x = x[x.notna().all(axis=1)]; sym = sym.loc[x.index]
    first = ~sym.duplicated(keep="first"); e = x[first.values]; e.index = sym[first.values].values; e.index.name = "gene"
    _NOTE.update( {"probes_in_matrix": len(rows), "probes_with_approved_symbol_and_complete": int(len(x)), "feature_file": m0})
    m = series_matrix("GSE158850"); t = m["!Sample_title"]
    sm = pd.DataFrame({"sample": m["!Sample_geo_accession"], "gsm": m["!Sample_geo_accession"], "participant": t.str.extract(r"^([A-Z]+\d+)V\d")[0], "visit": t.str.extract(r"V(\d)_")[0].map({"1": "pre", "2": "post"}),
                       "age_group": m["age group"], "sex": "male"})
    return e.sort_index(), sm


LABEL = "identified by the dated search; added with the template after the analyses were fixed; not used in the paper's analyses"
CFG = {
    "GSE65540": dict(gse="GSE65540", atlas_id="poitou_adipose_rna", panel="gse65540_adipose", load=load_gse65540,
                     notes=["15 women had gastric bypass and 7 adjustable gastric banding; pooled as bariatric surgery"],
                     description=dict(name="Poitou et al.", layer="transcriptome", tissue="subcutaneous adipose", platform="RNA-seq (Illumina HiSeq 2000; gene-level effective counts as deposited)",
                                      intervention="bariatric surgery (gastric bypass 15, adjustable gastric banding 7)", design="within-person, single group", time_to_post="3 months",
                                      sampling_phase="early after surgery", n_analyzed="", women_pct=100, age_years="NR", bmi="NR", weight_change_at_post="NR", medication="NR", accession="GSE65540",
                                      citation="Poitou 2015; PMID 25938420", license="CC BY 4.0")),
    "GSE341455": dict(gse="GSE341455", atlas_id="pileggi_muscle_rna", panel="gse341455_muscle", load=load_gse341455,
                      notes=["TPM as deposited (Salmon); the series text describes a methylation array, the deposited table is RNA-seq"],
                      description=dict(name="Pileggi et al.", layer="transcriptome", tissue="skeletal muscle (vastus lateralis)", platform="RNA-seq (Salmon TPM as deposited)",
                                       intervention="Roux-en-Y gastric bypass", design="within-person, single group", time_to_post="1 year", sampling_phase="NR", n_analyzed="", women_pct=100,
                                       age_years="NR", bmi="NR", weight_change_at_post="NR", medication="NR", accession="GSE341455", citation="Pileggi 2026; PMID 42537502", license="CC BY 4.0")),
    "GSE272133": dict(gse="GSE272133", atlas_id="kovac_muscle_rna", panel="gse272133_muscle", load=load_gse272133,
                      notes=["13 participants with and 13 without type 2 diabetes received the same intervention; pooled, as for the other atlas panels with groups"],
                      description=dict(name="Kovac et al.", layer="transcriptome", tissue="skeletal muscle (vastus lateralis)", platform="RNA-seq (BGI; StringTie counts as deposited)",
                                       intervention="bariatric surgery", design="within-person; with and without type 2 diabetes, pooled", time_to_post="52 weeks", sampling_phase="NR", n_analyzed="",
                                       women_pct="", age_years="NR", bmi="NR", weight_change_at_post="NR", medication="NR", accession="GSE272133", citation="Kovac 2024; PMID 38977261", license="CC BY 4.0")),
    "GSE282733": dict(gse="GSE282733", atlas_id="wang_muscle_rna", panel="gse282733_muscle", load=load_gse282733,
                      leave_out={p: "samples exchanged with another participant in the deposit (independent screen: each baseline matches the other's follow-up; HLA-DRB5 differs by more than 2 log2 units within the labelled pair)" for p in ("P53", "P57", "P140", "P145")},
                      notes=["the deposit records no sex, age, arm or weight; expression sex is used only to screen identity"],
                      description=dict(name="Wang et al.", layer="transcriptome", tissue="skeletal muscle", platform="RNA-seq (featureCounts gene counts as deposited)",
                                       intervention="diet and exercise (lifestyle intervention), 16 weeks", design="within-person, single group", time_to_post="16 weeks", sampling_phase="NR", n_analyzed="",
                                       women_pct="0 (by expression; the deposit records no sex)", age_years="NR", bmi="NR", weight_change_at_post="about 10%, as reported for the study", medication="NR", accession="GSE282733", citation="Wang 2025; PMID 40683252", license="CC BY 4.0")),
    "GSE158850": dict(gse="GSE158850", atlas_id="vion_muscle_rna", panel="gse158850_muscle", load=load_gse158850,
                      notes=["two-colour array: values are log2 ratios against a reference pool, so the expression filter and the highest-mean rule of the other panels cannot be applied",
                             "younger (30-40 years) and older (60-70 years) men received the same intervention; pooled"],
                      description=dict(name="Vion et al.", layer="transcriptome", tissue="skeletal muscle (vastus lateralis)", platform="Agilent 4x44K v2 two-colour array (GPL13497; log2 ratio to a reference pool, as deposited)",
                                       intervention="energy restriction (about 20% below requirement) with supervised exercise, 8 weeks", design="within-person; younger and older men, pooled", time_to_post="8 weeks",
                                       sampling_phase="NR", n_analyzed="", women_pct=0, age_years="30-40 and 60-70 by group (eligibility)", bmi="31-39 (eligibility)", weight_change_at_post="about 5%, as reported for the study",
                                       medication="NR", accession="GSE158850", citation="Vion 2021; PMID 34250814", license="CC BY 4.0")),
}

if __name__ == "__main__":
    for g in (sys.argv[1:] or list(CFG)):
        build(CFG[g])
