#!/usr/bin/env python3
"""Dated search of 2026-12-11 (D47, D51): one row per series that the search returned as a candidate, that the
project ever named, or that is in the registry. Sources: search_screen_2026-12-11.tsv (metadata screen),
search_named_series.json (GEO metadata of series named in project files), search_hits.tsv, REGISTRY via the
Additional file. Status words are fixed here. Output: search_series_status.tsv, search_series_status.json"""
import json, re, pandas as pd
from pathlib import Path
H = Path(__file__).resolve().parent
scr = pd.read_csv(H / "search_screen_2026-12-11.tsv", sep="\t", dtype=str, keep_default_na=False)
hits = pd.read_csv(H / "search_hits.tsv", sep="\t", dtype=str, keep_default_na=False)
found = set(hits.accession)
STATUS = [("likely eligible", "identified; likely eligible; not yet included"), ("borderline", "identified; 17 to 19 pairs; not yet included"),
          ("needs the publication", "identified; eligibility not decided from repository metadata"), ("same cohort", "same cohort as an included panel"),
          ("too small", "not eligible: fewer than 17 pairs"), ("not eligible", "not eligible: no before-and-after weight-loss contrast or not genome-wide"),
          ("not assessed", "identified by title; not assessed")]
rows = []
for r in scr.itertuples():
    st = next(v for k, v in STATUS if r.screen_class.startswith(k))
    for a in r.accession.split(";"):
        rows.append({"accession": a, "repository": r.repository, "tissue_layer": r.tissue_layer, "design": r.design_from_metadata, "pairs": r.pairs_estimate, "status": st, "note": r.note})
named = {  # read from search_named_series.json (GEO metadata fetched 2026-12-11)
 "GSE103682": ("skeletal muscle transcriptome", "short-term low-calorie diet", "8", "not eligible: fewer than 17 pairs", "PMID 30481042"),
 "GSE103768": ("adipose methylome", "one-year weight-loss intervention", "19", "identified; 17 to 19 pairs; not yet included", "sub-series of GSE103769; PMID 28978976"),
 "GSE135066": ("skeletal muscle transcriptome and methylome", "metabolic surgery, 52 weeks", "not derivable from metadata", "identified; eligibility not decided from repository metadata", "super-series of GSE134913; PMID 31519890"),
 "GSE164305": ("skeletal muscle methylome", "before and after gastric bypass", "7", "not eligible: fewer than 17 pairs", "PMID 33933146"),
 "GSE205891": ("adipose and skeletal muscle transcriptome", "worksite intensive lifestyle therapy against standard care, type 2 diabetes", "17 adipose, 14 muscle (both arms together)", "identified; 17 to 19 pairs; not yet included", "PMID 36084645; pairs per arm below 17"),
 "GSE218896": ("cultured adipocytes", "knock-down experiment", "-", "not eligible: no before-and-after weight-loss contrast or not genome-wide", "no publication linked"),
 "GSE230002": ("skeletal muscle transcriptome", "diet with or without exercise", "7 and 6", "not eligible: fewer than 17 pairs", "PMID 37365374")}
have = {r["accession"] for r in rows}
for a, (t, d, n, st, note) in named.items():
    assert a not in have, a
    rows.append({"accession": a, "repository": "GEO", "tissue_layer": t, "design": d, "pairs": n, "status": st, "note": note})
t = pd.DataFrame(rows)
i = t.index[t.accession == "GSE197285"]; assert len(i) == 1
b = json.load(open(H / "p18_build.json"))
t.loc[i, ["pairs", "status", "note"]] = ["54 on energy restriction (50 analyzed) and 18 controls", "included after the search, as a validation cohort only (P18)", "Schutte 2022, PMID 35102369; Wageningen, as Van Bussel et al."]
big = {"GSE282733", "GSE341455", "GSE272133", "GSE272137", "GSE158850", "GSE65540"}
t["meets_primary_size_20"] = t.accession.map(lambda a: "yes" if a in big else ("validation cohort" if a == "GSE197285" else ""))
t["returned_by_search"] = t.accession.map(lambda a: "yes" if a in found else "no (named in project files)")
t = t.sort_values(["status", "repository", "accession"]); t.to_csv(H / "search_series_status.tsv", sep="\t", index=False)
log = json.load(open(H / "search_log.json"))
summ = {"rows": len(t), "by_status": t.status.value_counts().to_dict(), "geo_rows": int((t.repository == "GEO").sum()),
        "meets_primary_size_not_included": sorted(big), "named_not_returned": sorted(t.accession[t.returned_by_search != "yes"])}
json.dump(summ, open(H / "search_series_status.json", "w"), indent=1); print(json.dumps(summ, indent=1))
print({k: (v if len(str(v)) < 200 else "...") for k, v in log.items()})
