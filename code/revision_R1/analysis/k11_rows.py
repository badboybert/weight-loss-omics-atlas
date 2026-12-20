#!/usr/bin/env python
"""Revision R1, K11 (2026-12-10): four quoted values that had no sheet row (focused check, must-fix 4). Deterministic.
Output: k11_rows.json"""
import json, re, numpy as np, pandas as pd
from replib import HERE
ROOT = HERE.parents[2]; out = {}
# 1. Vink weight change of the analysed pairs, by GEO subject label (the end-of-diet arrays of subjects 25 and 26 are
#    exchanged in the deposit and re-paired in `participant`; weight must follow the title's subject, not the array)
s = pd.read_csv(HERE / "panels" / "gse77962_adipose.samples.tsv", sep="\t")
s["subject"] = s.title.str.extract(r"subject (\d+)")[0].astype(int)
pr = pd.read_csv(HERE / "effects" / "gse77962_adipose__baseline_to_end.pairs.tsv", sep="\t", dtype=str)
ana = set(s.set_index("sample").loc[pr.pre, "subject"])  # baseline arrays carry the right subject
w = s.pivot(index="subject", columns="visit", values="weight (kg)").loc[sorted(ana)]
arm = s[s.visit == "baseline"].set_index("subject").arm.reindex(w.index); d = w.end_wl - w.baseline; assert d.notna().all() and len(d) == 48
out["vink_weight"] = {a: {"n": int((arm == a).sum()), "mean_kg": float(d[arm == a].mean()), "sd_kg": float(d[arm == a].std(ddof=1))} for a in ("LCD", "VLCD")}
out["vink_weight"]["all"] = {"n": 48, "mean_kg": float(d.mean()), "sd_kg": float(d.std(ddof=1))}
# 2. Yousri per-protein paired n, three contrasts (Table S1)
x = pd.read_excel(ROOT / "data" / "proteome" / "raw" / "yousri_tables_s003.xlsx", sheet_name="Supplementary_Table1", header=None).iloc[3:, :18]
x = x[x[0].notna() & pd.to_numeric(x[10], errors="coerce").notna()]; assert len(x) == 1297
out["yousri_n"] = {k: [int(pd.to_numeric(x[c]).min()), int(pd.to_numeric(x[c]).max())] for k, c in (("12y_vs_baseline", 9), ("2y_vs_baseline", 12), ("12y_vs_2y", 15))}
# 3. CENTRAL participants also in DIRECT-PLUS
c = pd.read_csv(HERE / "panels_meth" / "central.pairs.tsv", sep="\t", dtype=str); cf = json.load(open(HERE / "central_rule_f.json"))
both = int((c.in_directplus == "True").sum()); out["central_overlap"] = {"in_both": both, "removed": cf["removed_also_in_analysed_directplus"], "remain_in_central": both - cf["removed_also_in_analysed_directplus"], "central_n": cf["central_rule_f"]}
json.dump(out, open(HERE / "k11_rows.json", "w"), indent=1); print(json.dumps(out))
