#!/usr/bin/env python3
"""Revision R1, K21 (D61): GSE272137, skeletal-muscle methylation (EPIC), before and 52 weeks after bariatric surgery.
Deposited ComBat-normalised beta values; effect = mean within-person difference in beta (post - pre), paired t.
Pairs are formed from the sample titles (<group>_Participant_<k>_w0 / _w52); all 26 are used. The identity screen of
the RNA panels cannot be applied to beta values of autosomal CpGs here; the paired RNA series (GSE272133, same
participants and titles) passed it. Writes 06_atlas/incoming/kovac_muscle_meth/{cohort_table,cohort_description}.tsv.
Streams the file in chunks; re-run from scratch if interrupted (about two minutes)."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
HERE = Path(__file__).resolve().parent; R1 = HERE.parent
F = R1.parent / "data" / "k21_series" / "GSE272137" / "GSE272137_processed_data_methylation.tsv.gz"
out = R1 / "06_atlas" / "incoming" / "kovac_muscle_meth"; out.mkdir(parents=True, exist_ok=True)
cols = pd.read_csv(F, sep="\t", nrows=0).columns[1:]
part = sorted({c.rsplit("_w", 1)[0] for c in cols}); pre = [p + "_w0" for p in part]; post = [p + "_w52" for p in part]
assert len(cols) == 52 and set(pre + post) == set(cols) and len(part) == 26, len(cols)
res = []; nrow = 0; nna = 0
for ch in pd.read_csv(F, sep="\t", index_col=0, chunksize=100000):
    nrow += len(ch); D = ch[post].to_numpy(float) - ch[pre].to_numpy(float); ok = np.isfinite(D).all(axis=1); nna += int((~ok).sum())
    D = D[ok]; n = D.shape[1]; m = D.mean(axis=1); sd = D.std(axis=1, ddof=1); v = sd > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        t = m / (sd / np.sqrt(n))
    res.append(pd.DataFrame({"feature": ch.index[ok][v], "effect": m[v], "se": (sd / np.sqrt(n))[v], "n": n, "p": 2 * stats.t.sf(np.abs(t[v]), n - 1), "d": (m / np.where(v, sd, 1))[v]}))
    print(nrow, flush=True)
t = pd.concat(res, ignore_index=True); assert t.feature.is_unique
t.to_csv(out / "cohort_table.tsv", sep="\t", index=False, lineterminator="\n", float_format="%.6g")
pd.DataFrame([dict(name="Kovac et al.", layer="methylome", tissue="skeletal muscle (vastus lateralis)", platform="Illumina EPIC v1 (ComBat-normalised beta as deposited)",
                   intervention="bariatric surgery", design="within-person; with and without type 2 diabetes, pooled", time_to_post="52 weeks", sampling_phase="NR", n_analyzed=26, women_pct=81,
                   age_years="NR", bmi="NR", weight_change_at_post="NR", medication="NR", accession="GSE272137", citation="Kovac 2024; PMID 38977261", analysis_set="atlas only", reason="identified by the dated search; added with the template after the analyses were fixed; not used in the paper's analyses", license="CC BY 4.0")]).to_csv(out / "cohort_description.tsv", sep="\t", index=False, lineterminator="\n")
rep = {"atlas_id": "kovac_muscle_meth", "gse": "GSE272137", "samples": 52, "pairs_used": 26, "pairs_left_out": {}, "cpgs_in_deposit": nrow, "cpgs_with_missing_value_dropped": nna, "cpgs": int(len(t)),
       "notes": ["identity screen not applicable to the deposited beta values; same participants as GSE272133", "13 with and 13 without type 2 diabetes, pooled"]}
json.dump(rep, open(HERE / "k21_build_kovac_muscle_meth.json", "w"), indent=1); print(rep)
