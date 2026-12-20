#!/usr/bin/env python
"""Revision R1, D47 (K19): dated, documented dataset search as a completeness check of the registry.
Repositories: GEO DataSets (NCBI E-utilities, db=gds, series only), BioStudies/ArrayExpress, PRIDE. MetaboLights was NOT searched.
Every raw response is saved under search_2026-12-11/ (re-run skips saved pages). Output: search_hits.tsv, search_log.json.
"""
import json, os, ssl, time, urllib.parse, urllib.request, datetime
import certifi, pandas as pd
from replib import HERE
OUT = HERE / "search_2026-12-11"; CTX = ssl.create_default_context(cafile=certifi.where()); assert CTX.verify_mode == ssl.CERT_REQUIRED
KEY = os.environ.get("NCBI_API_KEY", "")
TERMS = ['"weight loss"', '"weight reduction"', '"bariatric surgery"', '"gastric bypass"', '"sleeve gastrectomy"', '"caloric restriction"', '"calorie restriction"',
         '"energy restriction"', '"low calorie diet"', '"very low calorie diet"', '"lifestyle intervention"', 'semaglutide', 'liraglutide', 'tirzepatide']
TYPES = ['"expression profiling by array"', '"expression profiling by high throughput sequencing"', '"methylation profiling by array"',
         '"methylation profiling by high throughput sequencing"', '"protein profiling by mass spec"', '"protein profiling by protein array"']
GEO_Q = "(" + " OR ".join(TERMS) + ') AND "Homo sapiens"[Organism] AND gse[Entry Type] AND (' + " OR ".join(t + "[DataSet Type]" for t in TYPES) + ")"
def get(url, name):
    f = OUT / name
    if f.exists(): return f.read_bytes()
    for a in range(4):
        try:
            b = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "dataset-search-script"}), context=CTX, timeout=90).read(); f.write_bytes(b); time.sleep(0.4); return b
        except Exception as e:
            err = e; time.sleep(3 * (a + 1))
    raise err
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"; k = ("&api_key=" + KEY) if KEY else ""
log = {"date": datetime.date.today().isoformat(), "geo_query": GEO_Q, "terms": TERMS}
r = json.loads(get(E + "esearch.fcgi?db=gds&retmode=json&retmax=10000&term=" + urllib.parse.quote(GEO_Q) + k, "geo_esearch.json"))["esearchresult"]
ids = r["idlist"]; log["geo_hits"] = int(r["count"]); assert len(ids) == int(r["count"]), (len(ids), r["count"])
rows = []
for i in range(0, len(ids), 200):
    s = json.loads(get(E + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[i:i + 200]) + k, f"geo_esummary_{i:05d}.json"))["result"]
    for u in s["uids"]:
        x = s[u]; rows.append({"repository": "GEO", "accession": x["accession"], "title": x["title"], "n_samples": int(x["n_samples"] or 0), "type": x["gdstype"], "date": x["pdat"],
                               "pmids": ";".join(map(str, x.get("pubmedids", []))), "summary": x["summary"]})
    print("geo", i, len(rows), flush=True)
# BioStudies (ArrayExpress collection), PRIDE, MetaboLights: one query per term, human
for t in TERMS:
    q = urllib.parse.quote(t); nm = t.strip('"').replace(" ", "_")
    page = 1
    while True:
        j = json.loads(get(f"https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?query={q}&organism=homo+sapiens&pageSize=100&page={page}", f"ae_{nm}_{page}.json"))
        for h in j.get("hits", []): rows.append({"repository": "ArrayExpress", "accession": h["accession"], "title": h.get("title", ""), "n_samples": 0, "type": "", "date": h.get("release_date", ""), "pmids": "", "summary": h.get("content", "")[:1500]})
        if page * 100 >= j.get("totalHits", 0): break
        page += 1
    log.setdefault("arrayexpress_hits", {})[t] = j.get("totalHits", 0)
    page = 0
    while True:
        j = json.loads(get(f"https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword={q}&filter=organisms%3D%3DHomo%20sapiens%20(human)&pageSize=100&page={page}", f"pride_{nm}_{page}.json"))
        ps = j if isinstance(j, list) else j.get("_embedded", {}).get("compactprojects", [])
        for h in ps: rows.append({"repository": "PRIDE", "accession": h["accession"], "title": h.get("title", ""), "n_samples": 0, "type": "", "date": h.get("submissionDate", ""), "pmids": "", "summary": h.get("projectDescription", "")})
        tot = tot + len(ps) if page else len(ps)
        if len(ps) < 100: break
        page += 1
    log.setdefault("pride_hits", {})[t] = tot
    print("ebi", t, flush=True)
d = pd.DataFrame(rows).drop_duplicates(["repository", "accession"]); d.to_csv(HERE / "search_hits.tsv", sep="\t", index=False)
log["unique_records"] = d.repository.value_counts().to_dict(); json.dump(log, open(HERE / "search_log.json", "w"), indent=1); print(json.dumps({k: v for k, v in log.items() if k != "geo_query"}, indent=1))
