#!/usr/bin/env python
"""Revision R1, K12: baseline values for the participants analysed in Leipzig (16) and Landen et al. (52). Deterministic.
Output: k12_rows.json"""
import gzip, json, re, numpy as np, pandas as pd
from replib import HERE
ROOT = HERE.parents[2]; out = {}
# ---- Leipzig (E-MTAB-13564): 16 analysed individuals, values at the earlier sample
s = pd.read_csv(ROOT / "data/methylation/leipzig_e13564/E-MTAB-13564.sdrf.txt", sep="\t")
s = s.rename(columns=lambda c: c.replace("Characteristics[", "").rstrip("]")).drop_duplicates(["Source Name"])
pr = pd.read_csv(HERE / "panels_meth/leipzig.pairs.tsv", sep="\t", dtype=str); ids = set(pr.participant.astype(int)); assert len(ids) == 16
s["individual"] = s["individual"].astype(int); assert ids <= set(s.individual)
def base(d):
    e = d.sort_values("age").groupby("individual").first(); l = d.sort_values("age").groupby("individual").last()
    return {"n": len(e), "women": int((e.sex.str.lower() == "female").sum()), "age_mean": float(e.age.mean()), "age_sd": float(e.age.std()),
            "age_min": float(e.age.min()), "age_max": float(e.age.max()), 
            "bmi_sdrf_mean": float(e.bmi.mean()), "bmi_sdrf_sd": float(e.bmi.std()),
            "weight_change_kg_mean": float((l.weight - e.weight).mean()), "weight_change_kg_sd": float((l.weight - e.weight).std()),
            "weight_change_pct_mean": float((100 * (l.weight - e.weight) / e.weight).mean()), "weight_change_pct_sd": float((100 * (l.weight - e.weight) / e.weight).std()),
            "years_between_mean": float((l.age - e.age).mean()), "years_between_min": float((l.age - e.age).min()), "years_between_max": float((l.age - e.age).max())}
out["leipzig_16"] = base(s[s.individual.isin(ids)]); out["leipzig_all"] = base(s); out["leipzig_excluded"] = sorted(set(s.individual) - ids)
# ---- Landen et al. (GSE171140): 68 PRE-to-4WP pairs from 52 distinct individuals
meta = {}
with gzip.open(ROOT / "data/methylation/raw/GSE171140_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"): break
        if line.startswith("!Sample_"):
            p = [x.strip('"') for x in line.rstrip("\n").split("\t")]; meta.setdefault(p[0], []).append(p[1:])
gsm = meta["!Sample_geo_accession"][0]; title = dict(zip(gsm, meta["!Sample_title"][0])); desc = {g: "" for g in gsm}
for row in meta.get("!Sample_description", []):
    for g, v in zip(gsm, row): desc[g] += " " + v
ch = {g: {} for g in gsm}
for row in meta["!Sample_characteristics_ch1"]:
    for g, v in zip(gsm, row):
        if ": " in v: k, x = v.split(": ", 1); ch[g][k.lower()] = x
ss = pd.read_csv(ROOT / "data/methylation/gse171140_samplesheet.tsv", sep="\t"); assert set(ss.gsm) <= set(gsm)
parent = {g: g for g in gsm}
def find(a):
    while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
    return a
for g in gsm:
    for o in re.findall(r"GSM\d+", desc[g]):
        if o in parent: parent[find(g)] = find(o)
ss["key"] = ss.cohort + "|" + ss.subject
for k, d in ss.groupby("key"):  # samples of one subject label in one cohort are one person
    gl = list(d.gsm)
    for o in gl[1:]: parent[find(gl[0])] = find(o)
sid = {}
for g in ss.gsm:  # the deposit's own subject id links the first and second intervention of one person
    v = ch[g].get("subject id", "")
    if v: parent[find(g)] = find(sid.setdefault(v, g))
ss["person"] = ss.gsm.map(find)
pre = ss[ss.timepoint == "PRE"].groupby("key").gsm.first(); has = ss.groupby("key").timepoint.apply(set)
pairs = [k for k in pre.index if {"PRE", "4WP"} <= has[k]]
b = pd.DataFrame({"key": pairs, "gsm": pre[pairs].values}); b["person"] = b.gsm.map(find)
b["sex"] = b.gsm.map(lambda g: ch[g].get("sex", ch[g].get("gender", ""))); b["age"] = pd.to_numeric(b.gsm.map(lambda g: ch[g].get("age", "")), errors="coerce")
out["landen_pairs"] = {"n": len(b), "women": int(b.sex.str.lower().str.startswith("f").sum()), "age_mean": float(b.age.mean()), "age_sd": float(b.age.std())}
p = b.sort_values("age").groupby("person").first()  # each person at the first analysed baseline
out["landen_52"] = {"n": len(p), "women": int(p.sex.str.lower().str.startswith("f").sum()), "age_mean": float(p.age.mean()), "age_sd": float(p.age.std()),
                    "age_min": float(p.age.min()), "age_max": float(p.age.max()), "people_with_two_pairs": int((b.groupby("person").size() == 2).sum()),
                    "characteristics_keys": sorted({k for g in gsm for k in ch[g]})}
assert out["landen_52"]["n"] == 52 and out["landen_pairs"]["n"] == 68 and out["landen_52"]["people_with_two_pairs"] == 16
json.dump(out, open(HERE / "k12_rows.json", "w"), indent=1); print(json.dumps(out, indent=1))
