#!/usr/bin/env python3
"""Revision R1, plan P1-P4: rebuild the adipose and liver expression panels at participant level.

One rule for every panel:
  * values on a log2 scale; a gene is represented by its probe (or Ensembl ID) with the highest mean
    expression in the baseline samples -- a choice that does not look at the change being tested;
  * a contrast is post minus pre within the same participant;
  * n is the length of the pair list written here, never a number typed elsewhere.

Outputs (under 04_analysis/):
  panels/<panel>.expr.parquet     genes x samples, log2
  panels/<panel>.samples.tsv      sample, participant, visit, arm (+ deposited covariates)
  effects/<panel>__<contrast>.tsv gene, mean_change, sd_change, se, t, p, q, n
  panels_built.tsv                one row per panel x contrast with n and arm counts

Run from anywhere:  python build_panels.py [panel ...]
"""
import gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
WLO = HERE.parents[2]                       # weight-loss.omics
TX = WLO / "data" / "transcriptome"
RAW = TX / "raw"
PAN = HERE / "panels"; EFF = HERE / "effects"
PAN.mkdir(exist_ok=True); EFF.mkdir(exist_ok=True)
CANON = re.compile(r"^[A-Z][A-Z0-9-]*$")


# ---------- readers ----------
def read_series_matrix(path):
    """-> (expr probes x GSM, samples DataFrame with one column per characteristic + title)."""
    gsm = title = None; chars = []; skip = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            if line.startswith("!Sample_geo_accession"):
                gsm = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                title = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([v.strip('"') for v in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                skip = i + 1; break
    sm = pd.DataFrame({"sample": gsm, "title": title})
    for row in chars:
        keys = {v.split(":", 1)[0].strip() for v in row if ":" in v}
        if len(keys) != 1:
            raise ValueError(f"{path.name}: mixed characteristic keys {keys}")
        sm[keys.pop()] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in row]
    expr = pd.read_csv(path, sep="\t", skiprows=skip, index_col=0, comment="!", low_memory=False)
    expr.index = expr.index.astype(str); expr.columns = [c.strip('"') for c in expr.columns]
    expr = expr.apply(pd.to_numeric, errors="coerce")
    if list(expr.columns) != gsm:
        raise ValueError(f"{path.name}: matrix columns differ from the sample list")
    return expr, sm


def geo_annot_symbols(path):
    """GEO .annot.gz: column 3 is the gene symbol."""
    out = {}; intab = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"): intab = True; continue
            if line.startswith("!platform_table_end"): break
            if intab:
                p = line.rstrip("\n").split("\t")
                if p[0] != "ID" and len(p) > 2 and p[2] and "///" not in p[2]:
                    out[p[0]] = p[2]
    if len(out) < 5000:
        raise ValueError(f"{path.name}: only {len(out)} probes annotated")
    return out


def to_genes(expr, probe2sym, base_samples):
    """Keep annotated probes with a canonical symbol; one probe per gene by baseline mean."""
    sym = pd.Series(expr.index.map(probe2sym), index=expr.index)
    ok = sym.notna() & sym.astype(str).str.match(CANON)
    e = expr[ok.values]; sym = sym[ok.values]
    e = e.dropna(how="any")
    sym = sym.loc[e.index]
    order = e[base_samples].mean(axis=1).sort_values(ascending=False).index
    keep = sym.loc[order].drop_duplicates(keep="first").index
    g = e.loc[keep]; g.index = sym.loc[keep].values; g.index.name = "gene"
    return g.sort_index()


def contrast(expr, samples, pre_visit, post_visit, where=None):
    """Paired change post - pre. Returns (effect table, pair list)."""
    s = samples if where is None else samples[where(samples)]
    pre = s[s.visit == pre_visit].set_index("participant")["sample"]
    post = s[s.visit == post_visit].set_index("participant")["sample"]
    if not (pre.index.is_unique and post.index.is_unique):
        raise ValueError("more than one sample per participant and visit")
    ids = sorted(set(pre.index) & set(post.index))
    D = expr[post.loc[ids].values].to_numpy(float) - expr[pre.loc[ids].values].to_numpy(float)
    n = D.shape[1]; m = D.mean(axis=1); sd = D.std(axis=1, ddof=1); se = sd / np.sqrt(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = m / se
    p = 2 * stats.t.sf(np.abs(t), n - 1); p = np.where(np.isfinite(p), p, 1.0)
    tab = pd.DataFrame({"gene": expr.index, "mean_change": m, "sd_change": sd, "se": se, "t": t,
                        "p": p, "q": multipletests(p, method="fdr_bh")[1], "n": n})
    pairs = pd.DataFrame({"participant": ids, "pre": pre.loc[ids].values, "post": post.loc[ids].values})
    return tab, pairs


# ---------- panels: each returns (gene-level expr, samples) ----------
def gse84046():
    expr, sm = read_series_matrix(TX / "GSE84046_series_matrix.txt.gz")
    sm = sm.rename(columns={"subjectid": "participant", "sexe": "sex"})
    sm["visit"] = sm["time of sampling (before/after)"].map({"before": "baseline", "after": "end_wl"})
    sm["arm"] = sm["protein content restricted diet"].map({"high": "high_protein", "normal": "normal_protein"})
    g = to_genes(expr, geo_annot_symbols(RAW / "GPL11532.annot.gz"), sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse77962():
    expr, sm = read_series_matrix(RAW / "GSE77962_series_matrix.txt.gz")
    sm = sm.rename(columns={"subject_id": "participant", "Sex": "sex"})
    sm["visit"] = sm["time point"].map({"at study start": "baseline", "after weight loss period": "end_wl",
                                        "after weight stable period": "weight_stable"})
    sm["arm"] = sm["treatment"].map({"low-calorie diet": "LCD", "very-low-calorie diet": "VLCD"})
    g = to_genes(expr, geo_annot_symbols(RAW / "GPL11532.annot.gz"), sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse43471():
    expr, sm = read_series_matrix(RAW / "GSE43471_series_matrix.txt.gz")
    sm = sm.rename(columns={"participant_id": "participant", "gender": "sex", "sample group": "arm"})
    sm["visit"] = sm["time point"].map({"baseline": "baseline", "6 month": "end_wl"})
    expr = np.log2(expr.clip(lower=1))
    # technical replicates (participant 1): average within participant x visit
    cols = {}; rows = []
    for (pid, v), sub in sm.groupby(["participant", "visit"]):
        key = f"P{pid}_{v}"; cols[key] = expr[sub["sample"].tolist()].mean(axis=1)
        r = sub.iloc[0].to_dict(); r["sample"] = key; r["n_arrays"] = len(sub); rows.append(r)
    expr = pd.DataFrame(cols); sm = pd.DataFrame(rows)
    g = to_genes(expr, geo_annot_symbols(RAW / "GPL6947.annot.gz"), sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse199063():
    expr, sm = read_series_matrix(RAW / "GSE199063_series_matrix.txt.gz")
    sm = sm.rename(columns={"subject_id": "participant", "gender": "sex"})
    sm["visit"] = sm["time_point"].map({"Baseline": "baseline", "2_year": "year2", "5_year": "year5",
                                        "Control": "control"})
    sm["arm"] = np.where(sm.visit == "control", "control", "RYGB")
    expr = expr[expr.index.str.match(r"^(TC|HTA)")]
    plat = pd.read_csv(RAW / "GPL23126_platform_full.txt.gz", sep="\t", skiprows=1, comment="!", dtype=str,
                       usecols=["ID", "gene_assignment"])

    def first_symbol(ga):
        if not isinstance(ga, str) or ga in ("---", ""): return None
        f = [x.strip() for x in ga.split("///")[0].split("//")]
        return f[1] if len(f) >= 2 and f[1] not in ("", "---") else None
    p2s = {k: v for k, v in zip(plat["ID"], plat["gene_assignment"].map(first_symbol)) if v}
    g = to_genes(expr, p2s, sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse83452():
    expr, sm = read_series_matrix(TX / "GSE83452_series_matrix.txt.gz")
    sm = sm.rename(columns={"gender": "sex", "time": "visit0"})
    num = sm["sample name"].str.extract(r"patient\s+(\d+)(?:\s*\((\d+)\))?")
    sm["num"] = num[0].astype(int); sm["ref"] = num[1].astype(float)
    by = sm.set_index("num")
    sm["participant"] = ""
    for _, r in sm[sm.ref.notna()].iterrows():
        other = int(r.ref)
        if other in by.index and {r.visit0, by.loc[other, "visit0"]} == {"baseline", "follow-up"}:
            pid = "L" + "_".join(str(x) for x in sorted([r.num, other]))
            sm.loc[sm.num.isin([r.num, other]), "participant"] = pid
    sm = sm[sm.participant != ""].copy()
    sm["visit"] = sm["visit0"].map({"baseline": "baseline", "follow-up": "end_wl"})
    arm = sm[sm.visit == "end_wl"].set_index("participant")["type of intervention"]
    sm["arm"] = sm["participant"].map(arm).map({"Diet": "diet", "BS": "surgery"})
    p2s = json.load(open(RAW / "gpl16686_probe2sym_reporter.json"))
    g = to_genes(expr[sm["sample"].tolist()], p2s, sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse141221():
    meta = pd.DataFrame(json.load(open(RAW / "gse141221_meta.json")))
    meta["sample"] = meta["key"].str.replace(r"b$", "", regex=True)
    counts = pd.read_csv(RAW / "GSE141221_cleaned_count.csv.gz", index_col=0)
    meta = meta[meta["sample"].isin(counts.columns)].drop_duplicates("sample")
    sm = meta.rename(columns={"indiv": "participant"})[["sample", "participant", "cid", "gsm", "title"]].copy()
    sm["visit"] = sm["cid"].map({"CID1": "baseline", "CID2": "end_wl", "CID3": "weight_stable"})
    sm["arm"] = "LCD"
    # Nine participants whose samples change expression sex (XIST versus Y-linked genes) between visits: the
    # visits are not one person. Found by the R check of 2026-12-09 and confirmed here on the gene matrix.
    sm = sm[~sm["participant"].isin(["2-077-1", "2-077-2", "2-085-1", "2-085-2", "5-094-1", "5-094-2", "7-078-1",
                                     "9-092-1", "9-092-2"])]
    dup = sm.duplicated(["participant", "visit"], keep=False)
    if dup.any():
        raise ValueError(f"gse141221: {int(dup.sum())} samples share a participant and visit")
    c = counts[sm["sample"].tolist()].astype(float)
    cpm = c / c.sum(axis=0) * 1e6
    cpm = cpm[(cpm >= 1).sum(axis=1) >= 0.2 * cpm.shape[1]]
    expr = np.log2(cpm + 1.0)
    ens2sym = json.load(open(RAW / "gencode_v25_ens2sym.json"))
    p2s = {i: ens2sym.get(i.split(".")[0]) for i in expr.index}
    g = to_genes(expr, {k: v for k, v in p2s.items() if v}, sm[sm.visit == "baseline"]["sample"])
    return g, sm


def gse70529():
    """Magkos 2016. Visits A (before), B, C, D (5, 10, 15 % targets), each sampled weight-stable. Only A and D
    enter a contrast (P16); B and C stay in the matrix for the identity screen."""
    expr, sm = read_series_matrix(RAW / "GSE70529_series_matrix.txt.gz")
    sm["participant"] = sm["title"].str.extract(r"^(PWL\d+)-")[0]
    sm["visit"] = sm["condition"].map({"Before": "baseline", "5% weight loss": "wl5", "10% weight loss": "wl10",
                                       "15% weight loss": "end_wl"})
    sm["arm"] = "diet"
    g = to_genes(expr, geo_annot_symbols(RAW / "GPL6244.annot.gz"), sm[sm.visit == "baseline"]["sample"])
    return g, sm


# panel -> (builder, [(contrast name, pre, post, filter or None, analysis set)])
diet_arms = lambda s: s.arm.isin(["diet", "diet+exercise"])
PANELS = {
    "gse84046_adipose": (gse84046, [("baseline_to_end", "baseline", "end_wl", None, "primary")]),
    "gse141221_adipose": (gse141221, [("baseline_to_end", "baseline", "end_wl", None, "primary"),
                                      ("baseline_to_end_all3", "baseline", "end_wl", lambda s: s.all3, "P7"),
                                      ("baseline_to_stable", "baseline", "weight_stable", lambda s: s.all3, "P7"),
                                      ("end_to_stable", "end_wl", "weight_stable", lambda s: s.all3, "P7")]),
    "gse43471_adipose": (gse43471, [("baseline_to_end", "baseline", "end_wl", diet_arms, "primary"),
                                    ("baseline_to_end_exercise_only", "baseline", "end_wl",
                                     lambda s: s.arm == "exercise", "secondary")]),
    "gse77962_adipose": (gse77962, [("baseline_to_end", "baseline", "end_wl", None, "primary"),
                                    ("baseline_to_end_LCD", "baseline", "end_wl", lambda s: s.arm == "LCD", "P12b"),
                                    ("baseline_to_end_VLCD", "baseline", "end_wl", lambda s: s.arm == "VLCD", "P12b"),
                                    ("baseline_to_end_all3", "baseline", "end_wl", lambda s: s.all3, "P7"),
                                    ("baseline_to_stable", "baseline", "weight_stable", lambda s: s.all3, "P7"),
                                    ("end_to_stable", "end_wl", "weight_stable", lambda s: s.all3, "P7")]),
    "gse199063_adipose": (gse199063, [("baseline_to_end", "baseline", "year2", None, "primary"),
                                      ("baseline_to_year5", "baseline", "year5", None, "P8"),
                                      ("year2_to_year5", "year2", "year5", None, "P8")]),
    "gse70529_adipose": (gse70529, [("baseline_to_end", "baseline", "end_wl", None, "secondary")]),
    "gse83452_liver": (gse83452, [("baseline_to_end", "baseline", "end_wl", None, "primary"),
                                  ("baseline_to_end_diet", "baseline", "end_wl", lambda s: s.arm == "diet", "P2"),
                                  ("baseline_to_end_surgery", "baseline", "end_wl",
                                   lambda s: s.arm == "surgery", "P2")]),
}


# Sample-identity corrections, 2026-12-09. Each entry was found by the R check (verify_step2: autosomal
# person-specific genes) and is supported by the code side's own table (identity_check.py for sex changes,
# identity_check2.py for the rest). Flagged by the R check only and KEPT: liver L62_116 and L230_244.
IDENTITY = {
    "gse141221_adipose": {"drop_participants": ["4-066-1", "6-099-2"]},       # same-sex, not one person
    "gse77962_adipose": {"exchange": [("GSM2062528", "GSM2062531")]},         # end-of-diet arrays of 25 and 26
    "gse199063_adipose": {"drop_samples": ["GSM5963642", "GSM5963647"]},      # 5-year arrays of D71 and D80
    "gse83452_liver": {"exchange": [("GSM2203306", "GSM2203314")],            # follow-up arrays of 29 and 30
                       "drop_participants": ["L39_53", "L59_89", "L64_117",   # expression sex changes
                                             "L40_57", "L58_113", "L165_213", "L46_60"]},
}


def main(which):
    rows = []
    for name in which:
        fn, contrasts = PANELS[name]
        g, sm = fn()
        fix = IDENTITY.get(name, {})
        for a, b in fix.get("exchange", []):
            ia, ib = sm.index[sm["sample"] == a], sm.index[sm["sample"] == b]
            assert len(ia) == 1 and len(ib) == 1 and sm.loc[ia[0], "visit"] == sm.loc[ib[0], "visit"], (a, b)
            sm.loc[ia[0], "participant"], sm.loc[ib[0], "participant"] = sm.loc[ib[0], "participant"], sm.loc[ia[0], "participant"]
        gone = set(fix.get("drop_participants", [])) - set(sm["participant"]) | set(fix.get("drop_samples", [])) - set(sm["sample"])
        assert not gone, (name, gone)
        sm = sm[~sm["participant"].isin(fix.get("drop_participants", [])) & ~sm["sample"].isin(fix.get("drop_samples", []))].copy()
        if sm["visit"].isna().any():
            raise ValueError(f"{name}: unmapped visit label")
        g = g[sm["sample"].tolist()]
        # all3: participant has baseline, end of weight loss and the weight-stable visit (P7 uses only these)
        v = sm.groupby("participant")["visit"].agg(set)
        sm["all3"] = sm["participant"].map(v.map(lambda x: {"baseline", "end_wl", "weight_stable"} <= x))
        g.astype("float32").to_parquet(PAN / f"{name}.expr.parquet")
        sm.to_csv(PAN / f"{name}.samples.tsv", sep="\t", index=False)
        for cname, pre, post, where, aset in contrasts:
            tab, pairs = contrast(g, sm, pre, post, where)
            arm = sm.drop_duplicates("participant").set_index("participant")["arm"]
            pairs["arm"] = pairs["participant"].map(arm)
            tab.to_csv(EFF / f"{name}__{cname}.tsv", sep="\t", index=False)
            pairs.to_csv(EFF / f"{name}__{cname}.pairs.tsv", sep="\t", index=False)
            rows.append({"panel": name, "contrast": cname, "set": aset, "n_pairs": len(pairs),
                         "arms": json.dumps(pairs["arm"].value_counts().sort_index().to_dict()),
                         "n_genes": len(tab), "n_fdr05": int((tab.q < 0.05).sum())})
            print(rows[-1], flush=True)
    out = HERE / "panels_built.tsv"
    new = pd.DataFrame(rows)
    if out.exists():
        old = pd.read_csv(out, sep="\t")
        new = pd.concat([old[~old.panel.isin(which)], new])
    new.to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main(sys.argv[1:] or list(PANELS))
