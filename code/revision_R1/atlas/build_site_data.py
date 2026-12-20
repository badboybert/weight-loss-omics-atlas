#!/usr/bin/env python
"""Revision R1 atlas build (public since D76; publishing is a separate step: copy site/ to _pages_stage and push).
Reads the 49 per-comparison tables (04_analysis/atlas/*.parquet), REGISTRY.tsv, the approved atlas IDs (D43) and the
all-panel Additional file (per-panel descriptors), and writes a static site data tree under 06_atlas/site/data:
  registry.json                      one record per comparison
  tables/<id>.tsv.gz                 full table per comparison (schema v1 columns that can be filled locally)
  idx/<layer>/<shard>.json           search shards: FEATURE -> rows across comparisons
  features/<layer>.json              feature names for suggestions
Layers built: env ATLAS_LAYERS (default all four). Methylome: shards by the first six characters of the CpG ID,
tables without the repeated descriptor columns, and names/methylome (gene -> CpGs).
  names/<layer>/<shard>.json         TERM (approved symbol, previous symbol, alias, Ensembl, UniProt, HGNC ID) -> feature keys
Resumable: a table whose output is newer than its input and this script is skipped; shards are rebuilt per layer.
feature_id, gene and aliases come from the HGNC complete set (data/annotation/hgnc_2026-12-11, downloaded 2026-12-11,
md5 57ecce1c6388ebfba3f8c35e509f4f71); no alias is hand-written. A name that maps to more than one gene is left unmapped.
D70 (replaces the Yousri part of D36): the two Yousri comparisons are listed with a link to the source; no table is served."""
import os, re, json, gzip, sys, time
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
HERE = Path(__file__).resolve().parent; R1 = HERE.parent; SRC = R1 / "04_analysis" / "atlas"; OUT = HERE / "site" / "data"
LAYERS = os.environ.get("ATLAS_LAYERS", "transcriptome,proteome,metabolome,methylation").split(",")
reg = pd.read_csv(R1 / "03_ledger" / "REGISTRY.tsv", sep="\t"); assert len(reg) == 49
reg = pd.concat([reg, pd.read_csv(R1 / "03_ledger" / "REGISTRY_validation.tsv", sep="\t")], ignore_index=True); assert len(reg) == 50  # + the validation trial found by the dated search (C27)
added = pd.read_csv(R1 / "03_ledger" / "REGISTRY_added.tsv", sep="\t"); reg = pd.concat([reg, added], ignore_index=True); assert len(reg) == 56  # + six series entered through the add-a-cohort template (D61)
idm = pd.read_csv(R1 / "01_tables_out/2026-12-10_K13_reply-to-C19/ATLAS_ID_map.tsv", sep="\t", dtype=str); idm.columns = ["name", "legacy", "id"]
idm = idm[idm.id != "not in the atlas"]; L2ID = dict(zip(idm.legacy, idm.id)); assert len(L2ID) == 41 and len(set(L2ID.values())) == 41; L2ID["schutte_adipose (GSE197285)"] = "schutte_adipose_rna"
L2ID.update({p: p.split(" (")[0] for p in added.panel}); assert len(set(L2ID.values())) == 48
af = pd.read_csv(R1 / "01_tables_out/2026-12-11_K21_reply-to-C29-C33/ADDITIONAL_FILE_all_panels_draft15.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("Atlas ID")
LIC = {"yousri_rygb_2yr": "CC BY-NC-ND 4.0 (source's terms; published n, t and P only, printed to six significant digits)", "yousri_rygb_12yr": "CC BY-NC-ND 4.0 (source's terms; published n, t and P only, printed to six significant digits)",
       "reversal_emperor": "CC BY-NC 4.0 (source's terms)", "bagheri": "CC BY-NC 4.0 (source's terms)",
       }
# per-comparison time and phase for panels with more than one comparison (schema 1.1); text from the panel's own row
TIMES = {"diogenes_adipose_rna": {"baseline to end of diet": ("8 weeks", "during active weight loss"),
                                  "baseline to later visit": ("34 weeks (8-week diet, then 26 weeks on ad libitum diets)", "after the diet ended"),
                                  "end of diet to later visit": ("26 weeks on ad libitum diets after the 8-week diet", "after the diet ended")},
         "vink_adipose_rna": {"baseline to end of diet": ("end of diet (12 weeks or 5 weeks, by arm)", "during active weight loss"),
                              "baseline to stable weight": ("4 weeks at stable weight after the diet", "at confirmed stable weight"),
                              "end of diet to stable weight": ("4 weeks at stable weight after the diet", "at confirmed stable weight")},
         "kerr_adipose_rna": {"baseline to 2 years": ("2 years", "long after surgery"), "baseline to 5 years": ("5 years", "long after surgery"),
                              "2 to 5 years": ("from 2 to 5 years after surgery", "long after surgery; mean weight regain of 8 kg between the visits, as reported")},
         "lefebvre_liver_rna": {"baseline to post (both routes)": ("1 year after study entry", "NR for the diet program; after surgery, time since surgery NR"),
                                "diet route": ("1 year", "NR"), "surgery route": ("1 year after study entry", "after surgery (time since surgery NR; biopsy after 1 year of follow-up)")}}
ANN = R1.parents[1] / "signature-pivot" / "data" / "features"
KOVAC = {"kovac_muscle_rna": "Kovac et al., expression", "kovac_muscle_meth": "Kovac et al., methylation"}  # two panels of one study, as for Lindholm et al.
FILTERED = {"masood_plasma_prot", "liu_serum_prot", "bagheri_plasma_metab"}  # source tables that list only changed features
SELNOTE = {"bagheri_plasma_metab": "selected features: only the metabolites and lipids with P < 0.05 in at least one of the source's models; FDR as given by the source, over all it tested (1,244 metabolites and 943 lipids, separately)",
           "liu_serum_prot": "selected features: only the 38 proteins the source reported as changed; FDR as given by the source, over the 819 proteins it tested",
           "masood_plasma_prot": "selected features: only the 151 proteins the source reported as changed; the source gives no FDR and no standard error"}
SLOPE = {"bagheri_plasma_metab": ("trend over time (baseline, 3 and 12 months)", "slope over time from baseline in a mixed model, source units"),  # Table S5/S6 model 1
         "connolly_plasma_prot": ("per step of metformin dose", "slope per step of metformin dose in a mixed model, NPX (log2 scale); steps: none, 500 or 1,000 mg, 1,500 or 2,000 mg daily")}
WL = R1.parents[1]
def source_stats(aid, d):
    """Values read from the source where the stored table held a derived or constant one (D94)."""
    if aid == "bagheri_plasma_metab":
        s = pd.read_csv(WL / "data/metabolome/reversal_raw/bagheri_reversal.tsv", sep="\t"); assert (s.metabolite.astype(str).values == d.feature.values).all() and np.allclose(s.p, d.p)
        d["q"] = s.fdr.to_numpy(float)
    if aid == "liu_serum_prot":
        s = pd.read_csv(WL / "data/proteome/dapagliflozin_proteome_reversal.tsv", sep="\t"); assert (s.UniProt.values == d.feature.values).all() and np.allclose(s.rev_p, d.p)
        d["q"] = s.rev_q.to_numpy(float)
    if aid == "masood_plasma_prot": d[["se", "q", "d"]] = np.nan  # the standard error was back-calculated from P; the source gives none
    if aid in SLOPE: d["d"] = np.nan  # a model slope has no within-person standardized change
    if aid in ("palau_serum_metab", "weweralbrechtsen_plasma_prot"):  # participants differ by row
        f, k = ("data/metabolome/reversal_raw/palau_reversal.tsv", "metabolite") if aid.startswith("palau") else ("data/proteome/bariatric_ms_proteome_reversal.tsv", "UniProt")
        s = pd.read_csv(WL / f, sep="\t"); assert (s[k].astype(str).values == d.feature.values).all()
        d["n"] = s.n_pairs.to_numpy(float); d["d"] = d.effect / (d.se * np.sqrt(d.n))
CMPFAM = {("liver_table (GSE83452)", "diet route"): "Diet or lifestyle", ("liver_table (GSE83452)", "surgery route"): "Bariatric surgery"}
LAYNAME = {"methylation": "methylome"}
import hashlib, csv
HG = R1.parents[1] / "data" / "annotation" / "hgnc_2026-12-11" / "hgnc_complete_set.txt"; assert hashlib.md5(HG.read_bytes()).hexdigest() == "57ecce1c6388ebfba3f8c35e509f4f71"
hg = [x for x in csv.DictReader(open(HG, encoding="utf-8"), delimiter="\t") if x["status"] == "Approved"]; assert len(hg) > 40000
spl = lambda v: [t for t in v.split("|") if t]
SYM = {x["symbol"].upper(): x for x in hg}; assert len(SYM) == len(hg)
def multi(field):
    m = {}
    for x in hg:
        for t in spl(x[field]): m.setdefault(t.upper(), []).append(x)
    return m
PREV, ALIAS, UNI = multi("prev_symbol"), multi("alias_symbol"), multi("uniprot_ids")
def gene_of(feature, layer):
    """HGNC record for a measured name, or None. Symbols: approved, else a unique previous symbol, else a unique alias.
    Proteins named by UniProt accession(s): all accessions must point to one gene."""
    k = feature.upper()
    if layer == "proteome":
        toks = [t for t in re.split(r"[;|,_ ]+", k) if t]; hit = {x["hgnc_id"]: x for t in toks for x in UNI.get(t, [])}
        if toks and all(t in UNI for t in toks) and len(hit) == 1: return next(iter(hit.values()))
    if k in SYM: return SYM[k]
    cand = {x["hgnc_id"]: x for m in (PREV, ALIAS) for x in m.get(k, [])}  # previous symbols and aliases together
    return next(iter(cand.values())) if len(cand) == 1 else None
CARRY = {}
for x in hg:
    for t in {*spl(x["prev_symbol"]), *spl(x["alias_symbol"]), *spl(x["uniprot_ids"])}: CARRY.setdefault(t.upper(), set()).add(x["hgnc_id"])
def terms(x):
    """Search terms that lead to this gene and to no other: its approved symbol and IDs, and a previous symbol, alias or
    UniProt accession only if one gene carries it and it is not another gene's approved symbol."""
    own = {t for t in {*spl(x["prev_symbol"]), *spl(x["alias_symbol"]), *spl(x["uniprot_ids"])} if len(CARRY[t.upper()]) == 1 and SYM.get(t.upper(), x) is x}
    return ({x["symbol"], x["hgnc_id"], x["ensembl_gene_id"]} | own) - {""}
shkey = lambda key, k=2: re.sub(r"[^A-Z0-9]", "_", key[:k]).ljust(k, "_")
nomark = lambda t: re.sub(r"\s*\((?:[a-z](?:,\s*[a-z])*)\)", "", t)  # drop the table's footnote markers
def sig(x, k=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)): return None
    return float(f"{x:.{k}g}")
recs, t0 = [], time.time(); OUT.mkdir(parents=True, exist_ok=True); (OUT / "tables").mkdir(exist_ok=True)
for i, r in reg.iterrows():
    aid = L2ID[r.panel]; a = af.loc[aid]; slug = r.atlas_file.replace(".parquet", "").split("__", 1)[1]; cid = f"{aid}__{slug}"
    rec = dict(i=int(i), id=cid, atlas_id=aid, name=a["Panel"], layer=LAYNAME.get(r.layer, r.layer), tissue=r.tissue, intervention=a["Intervention as analyzed"],
               family=CMPFAM.get((r.panel, r.comparison), a["Intervention family"]), comparison=r.comparison, set=a["Analysis set"], n=int(r.n), effect_unit="paired t statistic, as published" if r.panel.startswith("yousri") else r.effect_unit,
               source=r.source, citation=a["Source"], accession=a["Accession"], time_to_post=nomark(a["Post-intervention sample"]), sampling_phase=nomark(a["Sampling phase"]), design=a["Design"],
               identity_check=a["Identity check"], license=LIC.get(r.panel, "CC BY 4.0"), features=int(r.features), file=f"tables/{cid}.tsv.gz")
    if r.layer == "transcriptome" and r.effect_unit == "source units": rec["effect_unit"] = "expression change on the variance-stabilized scale (close to log2)" if aid == "barberio2016_muscle_rna" else "log2 expression change"  # K27 Q5; GSE83352 is lumi variance-stabilized (verify_k27): rebuilt from the deposit by the submitted analysis, on the platform's own log2 scale
    if r.panel.startswith("yousri"):  # author, 2026-12-12: CC BY-NC-ND source; listed with a link, no table served
        rec.update(file=None, link="https://pubmed.ncbi.nlm.nih.gov/34796696/", effect_unit="not served",
                   license="CC BY-NC-ND 4.0 (source's terms): listed only; values are in Table S1 of the source", source_note="not served here: see Table S1 of Yousri et al. 2022 (paired t, P and n for each of 1,297 proteins)")
    if aid in TIMES: rec["time_to_post"], rec["sampling_phase"] = TIMES[aid][r.comparison]
    if rec["layer"] == "transcriptome" and rec["comparison"] == "as published":  # D72: tables rebuilt here from the deposits, so name the contrast
        rec["comparison"] = "metformin minus placebo" if aid == "kulkarni2018_adipose_rna" else "baseline to post"
    if r.panel == "bbs_metabolon": rec["n"] = None  # mixed-model estimates over 1,398 samples; no per-comparison n (see source_note)
    if r.panel == "bbs_metabolon": rec["source_note"] = "values from the published supplement (Sunderland 2026, PLoS Med, S2 Table, model 1): a covariate-adjusted mixed-model estimate over 1,398 samples; at most about 413 participants gave a follow-up sample; no standardized change is given"
    # fixes after the two testers of 15 December 2026 (06_atlas/TESTERS_2026-12-15.md)
    if aid in KOVAC: rec["name"] = KOVAC[aid]
    # fixes after the review of 17 December 2026 (D94)
    if aid in FILTERED: rec["selected"] = True; rec["source_note"] = SELNOTE[aid]
    if aid == "weweralbrechtsen_plasma_prot": rec["source_note"] = "503 proteins measured in at least 10 pairs; the FDR is computed here over these"
    if aid in SLOPE: rec["comparison"], rec["effect_unit"] = SLOPE[aid]; rec["model_slope"] = True
    rec["ci_method"] = "not served" if rec["file"] is None else "t distribution, n - 1 degrees of freedom" if r.source == "rebuilt" else "1.96 standard errors"
    recs.append(rec)
assert not [a for a in TIMES if sum(x["atlas_id"] == a for x in recs) != len(TIMES[a])]
assert len({x["id"] for x in recs}) == 56 and len({x["atlas_id"] for x in recs}) == 48
assert {x["atlas_id"] for x in recs} >= FILTERED | set(KOVAC) and len({x["name"] for x in recs}) == 48
done = 0
for lay in LAYERS:
    shards, names, nmidx, K = {}, {}, {}, (6 if lay == "methylation" else 2)
    genelayer = lay in ("transcriptome", "proteome"); nmap = 0
    for rec in [x for x in recs if x["layer"] == LAYNAME.get(lay, lay)]:
        if rec["file"] is None: continue  # listed only (Yousri et al.)
        r = reg.iloc[rec["i"]]; src = SRC / r.atlas_file; d = pd.read_parquet(src, columns=["feature", "effect", "se", "n", "p", "q", "d"]); assert len(d) == r.features, (rec["id"], len(d))
        d["feature"] = d.feature.astype(str); d["t"] = np.nan
        if r.panel == "bbs_metabolon":  # D57: the published table, not the preprint table
            pub = pd.read_csv(R1 / "04_analysis" / "effects_published" / "bbs_metabolon_sunderland2026.tsv", sep="\t").set_index("feature"); assert set(pub.index) == set(d.feature) and pub.index.is_unique
            pub = pub.loc[d.feature]; d["effect"], d["se"], d["p"] = pub.effect.to_numpy(float), pub.se.to_numpy(float), pub.p.to_numpy(float)
            o = np.argsort(d.p.to_numpy()); qq = np.empty(len(d)); qq[o] = np.minimum.accumulate((d.p.to_numpy()[o] * len(d) / np.arange(1, len(d) + 1))[::-1])[::-1]; d["q"] = np.minimum(qq, 1)
            d["d"] = np.nan; d["n"] = np.nan  # adjusted mixed-model estimate over 1,398 samples: no within-person standardized change, no per-row participant count (check verify_atlas3)
        source_stats(rec["atlas_id"], d)
        k_ = d.groupby("feature").cumcount() + 1; m_ = d.groupby("feature").feature.transform("size")
        d["assay_row"] = np.where(m_ > 1, k_.astype(str) + " of " + m_.astype(str), "")  # proteins measured by more than one assay: order in the source table
        if genelayer:
            g = {f: gene_of(f, lay) for f in d.feature.unique()}
            d["feature_id"] = [g[f]["ensembl_gene_id"] if g[f] else "" for f in d.feature]; d["gene"] = [g[f]["symbol"] if g[f] else "" for f in d.feature]
            d["aliases"] = ["|".join(spl(g[f]["prev_symbol"]) + spl(g[f]["alias_symbol"])) if g[f] else "" for f in d.feature]
            rec["mapped_to_gene"] = int((d.gene != "").sum()); nmap += rec["mapped_to_gene"]
            for f, x in g.items():
                if x:
                    for t in terms(x): nmidx.setdefault(t.upper(), set()).add(f.upper())
        if r.panel.startswith("yousri"):  # D36: published columns only
            x = pd.read_excel(R1.parents[1] / "data" / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None).iloc[3:, :18]
            x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]; c = 9 if "12" in r.panel else 12; assert len(x) == 1297 and (x[0].astype(str).values == d.feature.values).all()
            d["n"], d["t"], d["p"] = (pd.to_numeric(x[c + k]).to_numpy(float) for k in range(3)); d[["effect", "se", "q", "d"]] = np.nan  # read from the source table, not back-computed
        if d.se.notna().sum() == 0: rec["ci_method"] = "none: the source gives no standard error"
        z = d.se == 0  # zero variance: no estimate (schema: missing is empty, never 0)
        d.loc[z, ["effect", "se", "p", "q", "d"]] = np.nan
        if "between-arm" in rec["design"]: d["d"] = np.nan  # schema: d is empty for between-arm effects
        tq = stats.t.ppf(0.975, np.maximum(d.n - 1, 1)) if r.source == "rebuilt" else 1.96
        num = d[["effect", "se", "p", "q", "d", "t"]].to_numpy(float); assert np.isfinite(num[~np.isnan(num)]).all(), rec["id"]
        d["ci_lo"] = d.effect - tq * d.se; d["ci_hi"] = d.effect + tq * d.se
        out = OUT / rec["file"]
        if not (out.exists() and out.stat().st_mtime > max(src.stat().st_mtime, Path(__file__).stat().st_mtime)):
            full = d[["feature"] + (["feature_id", "gene", "aliases"] if genelayer else []) + (["assay_row"] if lay == "proteome" else []) + ["effect", "se", "ci_lo", "ci_hi", "n", "p", "q", "d", "t"]].copy()
            for k in (("atlas_id", "name", "comparison", "effect_unit", "citation", "accession", "license") if lay == "methylation" else ("atlas_id", "name", "layer", "tissue", "intervention", "comparison", "set", "effect_unit", "source", "citation", "accession", "time_to_post", "sampling_phase", "license")):
                full[k] = rec[k]
            if not r.panel.startswith("yousri"): full = full.drop(columns="t")
            tmp = out.with_suffix(".tmp"); 
            with gzip.open(tmp, "wt", encoding="utf-8", newline="\n", compresslevel=6) as fh: full.to_csv(fh, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
            os.replace(tmp, out)
        for f, e, se, lo, hi, n, p, q, dd, t, ar in zip(d.feature, d.effect, d.se, d.ci_lo, d.ci_hi, d.n, d.p, d.q, d.d, d.t, d.assay_row):
            key = f.upper(); sh = shkey(key, K)
            row = [rec["i"], sig(e), sig(se), None if n != n else int(n), sig(p, 3), sig(q, 4), sig(dd, 3)] if lay == "methylation" else [rec["i"], sig(e), sig(se), sig(lo), sig(hi), None if n != n else int(n), sig(p, 3), sig(q, 4), sig(dd), sig(t)] + ([ar] if ar else [])
            shards.setdefault(sh, {}).setdefault(key, []).append(row)
            if lay != "methylation": names.setdefault(key, f)
        done += 1; print(f"[{done}] {rec['id']} rows {len(d)}  {time.time() - t0:.0f}s", flush=True)
    if not shards: continue
    ld = OUT / "idx" / LAYNAME.get(lay, lay); ld.mkdir(parents=True, exist_ok=True)
    for old in ld.glob("*.json"): old.unlink()
    for sh, v in shards.items(): json.dump(v, open(ld / f"{sh}.json", "w", encoding="utf-8"), separators=(",", ":"), allow_nan=False)
    nd = OUT / "names" / LAYNAME.get(lay, lay); nd.mkdir(parents=True, exist_ok=True)
    for old in nd.glob("*.json"): old.unlink()
    if lay == "methylation":  # gene -> CpGs (EPIC annotation; CpGs measured in at least one comparison)
        have = {k for sv in shards.values() for k in sv}; gm = pd.read_csv(R1.parents[1] / "data" / "methylation" / "cpg_gene_map.tsv", sep="\t").dropna()
        for c, gs in zip(gm.cpg, gm.genes):
            if c.upper() in have:
                for gname in set(re.split(r"[;,]", gs)):
                    if not gname: continue
                    nmidx.setdefault(gname.upper(), set()).add(c)  # the array annotation's own symbol
                    x = gene_of(gname, "methylation")
                    if x:  # and the current HGNC names of that gene
                        for t in terms(x): nmidx.setdefault(t.upper(), set()).add(c)
        names = {}
    else:
        sugg = set(names.values()) | ({SYM[t]["symbol"] for t in nmidx if t in SYM} if lay == "proteome" else set())
        (OUT / "features").mkdir(exist_ok=True); json.dump(sorted(sugg, key=str.upper), open(OUT / "features" / f"{LAYNAME.get(lay, lay)}.json", "w", encoding="utf-8"), separators=(",", ":"))
    ns = {}
    for t, ks in nmidx.items(): ns.setdefault(shkey(t), {})[t] = sorted(ks)
    for sh, v in ns.items(): json.dump(v, open(nd / f"{sh}.json", "w", encoding="utf-8"), separators=(",", ":"))
    print(f"layer {lay}: names {len(nmidx)} terms in {len(ns)} shards; rows mapped to a gene {nmap}", flush=True)
    print(f"layer {lay}: {len(shards)} shards, {len(names)} features, {sum(len(x) for s in shards.values() for x in s.values())} rows", flush=True)
# gene annotations shown beside a gene (D53): as used in the analysis, with source and file date; no claim attached
fc = pd.read_csv(R1 / "04_analysis" / "functional_class_rebuilt.tsv", sep="\t", keep_default_na=False).set_index("gene")
dg = pd.read_csv(ANN / "druggability.tsv", sep="\t", keep_default_na=False).set_index("gene"); lo_ = pd.read_csv(ANN / "loeuf.tsv", sep="\t").set_index("gene"); ta = pd.read_csv(ANN / "tissue_tau.tsv", sep="\t").dropna(subset=["tau"]).drop_duplicates("gene").set_index("gene")
CLS = {"is_secreted": "secreted", "is_membrane": "membrane", "is_enzyme": "enzyme", "is_tf": "transcription factor", "is_kinase": "kinase"}
genes = sorted(set(fc.index) | set(lo_.index) | (set(dg.index) & set(SYM)) | (set(ta.index) & set(SYM))); arow = []; ash = {}
for g_ in genes:
    cl = "; ".join(v for k, v in CLS.items() if g_ in fc.index and int(fc.at[g_, k]) == 1)
    a_ = {"gene": g_, "protein_class_uniprot": cl, "druggable_dgidb": ("yes" if int(dg.at[g_, "druggable"]) == 1 else "no") if g_ in dg.index else "",
          "loeuf_gnomad": sig(float(lo_.at[g_, "loeuf"]), 3) if g_ in lo_.index and lo_.at[g_, "loeuf"] == lo_.at[g_, "loeuf"] else None,
          "tissue_specificity_tau_gtex": sig(float(ta.at[g_, "tau"]), 3) if g_ in ta.index else None}
    arow.append(a_); ash.setdefault(shkey(g_.upper()), {})[g_.upper()] = [a_["protein_class_uniprot"], a_["druggable_dgidb"], a_["loeuf_gnomad"], a_["tissue_specificity_tau_gtex"]]
ad = OUT / "annot"; ad.mkdir(exist_ok=True)
for old in ad.glob("*.json"): old.unlink()
for sh, v in ash.items(): json.dump(v, open(ad / f"{sh}.json", "w", encoding="utf-8"), separators=(",", ":"), allow_nan=False)
with gzip.open(OUT / "gene_annotations.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh: pd.DataFrame(arow).to_csv(fh, sep="\t", index=False, lineterminator="\n")
ANNSRC = {"protein_class_uniprot": "UniProtKB reviewed human entries, keywords and subcellular location, downloaded 2026-06-22", "druggable_dgidb": "DGIdb interaction and category files, downloaded 2026-06-22; the flag as used in the analysis, from entries keyed by gene symbol (entries keyed only by an Ensembl, UniProt or NCBI identifier are not resolved; blank = no symbol entry)",
          "loeuf_gnomad": "gnomAD v2.1.1, loss-of-function observed/expected upper bound", "tissue_specificity_tau_gtex": "Yanai tau on log2(TPM + 1), GTEx v8 median expression in 52 tissues (the two cell lines left out)"}
for x in recs: x["built"] = x["file"] is not None and (OUT / x["file"]).exists()
for old in (OUT / "tables").glob("yousri_*"): old.unlink()
assert sum(x["file"] is None for x in recs) == 2
built_layers = sorted(p.name for p in (OUT / "idx").iterdir() if any(p.glob("*.json")))
meta = dict(build="release 2026-12-17", with_table=sum(x["file"] is not None for x in recs), listed_only=sum(x["file"] is None for x in recs), built_on=time.strftime("%Y-%m-%d"), schema="v1", layers_built=built_layers,
            comparisons=len(recs), panels=len({re.sub(r"_(2|12)y$", "", x["atlas_id"]) if x["atlas_id"].startswith("yousri") else x["atlas_id"] for x in recs}),  # the two Yousri visits are one panel
            hgnc="HGNC complete set, file dated 2026-12-08", annotations=ANNSRC, annotated_genes=len(arow), not_yet=[l for l in ["transcriptome", "proteome", "metabolome", "methylome"] if l not in built_layers])
json.dump(dict(meta=meta, comparisons=recs), open(OUT / "registry.json", "w", encoding="utf-8", newline="\n"), indent=1, allow_nan=False)
print("registry.json", meta)
