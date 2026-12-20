#!/usr/bin/env python3
"""Fig. 7b: what the atlas returns for SCD, read from the built site tables (06_atlas/site/data), one row per comparison."""
import json, pandas as pd
from pathlib import Path
H = Path(__file__).resolve().parent; R = H.parent / "06_atlas" / "site" / "data"
NROW, NPAN = 31, 23  # 26 in 18 before the six series of D61; Poitou and four muscle series measure SCD
m = json.load(open(R / "registry.json", encoding="utf-8")); rows = []
TIS = {"subcutaneous adipose": "Adipose tissue", "liver": "Liver", "skeletal muscle": "Skeletal muscle"}
CMP = {"diet route": "Diet or lifestyle", "surgery route": "Bariatric surgery"}
for c in m["comparisons"]:
    if c["layer"] != "transcriptome": continue
    d = pd.read_csv(R / c["file"], sep="\t", keep_default_na=False, usecols=["gene", "effect", "ci_lo", "ci_hi", "n", "q"]); d = d[d.gene == "SCD"]
    for r in d.itertuples():
        rows.append(dict(panel=c["name"].replace(", expression", ""), tissue=TIS.get(c["tissue"], "Blood"), family=CMP.get(c["comparison"], c["family"]), comparison=c["comparison"],
                         set=c["set"].split(" ")[0], n=int(r.n), effect=float(r.effect), lo=r.ci_lo, hi=r.ci_hi, q=float(r.q)))
t = pd.DataFrame(rows); print(len(t), t.panel.nunique(), int((t.q < 0.05).sum())); assert len(t) == NROW and t.panel.nunique() == NPAN, (len(t), t.panel.nunique(), int((t.q < 0.05).sum()))
assert set(t.family) <= {"Diet or lifestyle", "Bariatric surgery", "Diet and surgery", "Drug", "Exercise"}, set(t.family)
t.to_csv(H / "data" / "fig7b.tsv", sep="\t", index=False, lineterminator="\n"); print(t.family.value_counts().to_dict(), t.tissue.value_counts().to_dict())
