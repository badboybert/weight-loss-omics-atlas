#!/usr/bin/env python
"""Revision R1, D46 (K19): rebuild the functional-class annotations from one named source, by script.
Source: UniProtKB human reviewed entries, data/features/raw/uniprot_human.tsv.gz (downloaded 2026-06-22; columns
primary gene name, Keywords, Gene Ontology, Subcellular location). The builder of the table used so far
(data/features/functional_class.tsv) is not on disk; this script states a rule and reports how far it reproduces it.
Rules (per gene; entries of one gene are pooled):
  secreted            keyword "Secreted" or "secreted" in the subcellular-location text
  membrane            keyword "Membrane" or "membrane" in the subcellular-location text
  enzyme              any of the keywords Oxidoreductase, Transferase, Hydrolase, Lyase, Isomerase, Ligase, Translocase
  transcription factor keyword "DNA-binding" with "Transcription" or "Transcription regulation", or GO "DNA-binding transcription factor activity"
  kinase              keyword "Kinase"
Output: functional_class_rebuilt.tsv, functional_class_rebuild_compare.json (this folder).
"""
import json, pandas as pd
from replib import HERE
F = HERE.parents[1] / "data" / "features"
u = pd.read_csv(F / "raw" / "uniprot_human.tsv.gz", sep="\t", dtype=str, keep_default_na=False); u.columns = ["gene", "kw", "go", "loc"]
u = u[u.gene != ""]; u["gene"] = u.gene.str.upper()
g = u.groupby("gene").agg(kw=("kw", ";".join), go=("go", "; ".join), loc=("loc", " ".join))
K = g.kw.map(lambda s: set(s.split(";"))); EC = {"Oxidoreductase", "Transferase", "Hydrolase", "Lyase", "Isomerase", "Ligase", "Translocase"}
new = pd.DataFrame({"is_secreted": K.map(lambda s: "Secreted" in s) | g["loc"].str.contains("secreted", case=False),
                    "is_membrane": K.map(lambda s: "Membrane" in s) | g["loc"].str.contains("membrane", case=False),
                    "is_enzyme": K.map(lambda s: bool(s & EC)),
                    "is_tf": K.map(lambda s: "DNA-binding" in s and bool(s & {"Transcription", "Transcription regulation"})) | g.go.str.contains("DNA-binding transcription factor activity", regex=False),
                    "is_kinase": K.map(lambda s: "Kinase" in s)}).astype(int)
new.index.name = "gene"; new.to_csv(HERE / "functional_class_rebuilt.tsv", sep="\t")
old = pd.read_csv(F / "functional_class.tsv", sep="\t", keep_default_na=False).set_index("gene"); sh = old.index.intersection(new.index)
out = {"genes_rebuilt": len(new), "genes_old": len(old), "shared": len(sh),
       "per_class": {c: {"rebuilt": int(new[c].sum()), "old": int(old[c].sum()), "differ_in_shared": int((new.loc[sh, c] != old.loc[sh, c]).sum())} for c in new.columns}}
json.dump(out, open(HERE / "functional_class_rebuild_compare.json", "w"), indent=1); print(json.dumps(out, indent=1))
