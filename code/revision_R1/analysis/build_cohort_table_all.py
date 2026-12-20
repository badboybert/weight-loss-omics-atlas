#!/usr/bin/env python
"""Revision R1, D38: all-panel cohort table for the Additional file, DERIVED from the evidence table (no hand-typed cell).
One row per registry panel (44 rows; the two Yousri visits are two rows of one panel = 43 panels).
Cell = corrected_value where the verdict is refuted/unsupported and a correction exists, else value_extracted.
Output: 01_tables_out/2026-12-10_K12_reply-to-C18/ADDITIONAL_FILE_all_panels_fulltext.tsv"""
import pandas as pd
from pathlib import Path
R1 = Path(__file__).resolve().parents[1]; L = R1 / "03_ledger"
e = pd.read_csv(L / "COHORT_TABLE_evidence_long.tsv", sep="\t", dtype=str).fillna("")
m = pd.read_csv(L / "MEMBERSHIP_44_panels.tsv", sep="\t", dtype=str).fillna("")
r = pd.read_csv(L / "REGISTRY.tsv", sep="\t", dtype=str).fillna("")
# a non-empty corrected_value supersedes value_extracted; for a confirmed row it is a later update (Stage 2), so both are shown
e["cell"] = [c if (v in ("refuted", "unsupported") and c) else (f"{c} [earlier: {x}]" if c else x) for v, c, x in zip(e.verdict, e.corrected_value, e.value_extracted)]
e["cell"] = [c + (" [not checked]" if v == "not checked" else "") for c, v in zip(e.cell, e.verdict)]
SYN = {"intervention": ["intervention", "intervention_delivered", "intervention_as_delivered"],
       "arms_analysed": ["arms_and_analysed", "arms_and_arms_analysed", "arms_analysed"],
       "time_to_post_sample": ["time_to_post", "time_to_post_sample", "time_baseline_to_post"],
       "weight_change": ["weight_change", "weight_change_at_post"],
       "baseline_glycaemia": ["baseline_glycaemia", "glycaemia"],
       "shares_participants_with": ["shares_participants_with", "shared_participants"]}
COLS = ["accession", "publication", "design", "intervention", "arms_analysed", "n_analysed", "sex", "age", "baseline_bmi", "baseline_glycaemia",  # n_analysed = the evidence text; n_analyzed_current = the membership-file n (people; equals the registry n except Yousri: 204 people, 191 to 201 pairs per protein)
        "time_to_post_sample", "weight_change", "sampling_phase", "platform", "medication", "attrition", "shares_participants_with"]
m["key"] = m.panel.str.split(" ").str[0]; r["key"] = r.panel.str.split(" ").str[0]
ids = r.groupby("key").identity_screened.first()
ncmp = {k: "; ".join(f"{c}: {n}" for c, n in zip(d.comparison, d.n)) for k, d in r.groupby("key")}
rows = []
for _, p in m.iterrows():
    g = e[e.panel == p.key]; assert len(g), p.key
    row = {"panel": p.panel, "layer": p.layer, "tissue": p.tissue, "analysis_set": p.set,
           "n_analyzed_current": p.n_analysed, "n_basis": p.n_source, "n_by_comparison_in_atlas": ncmp.get(p.key, "not in the atlas")}
    for c in COLS:
        v = g[g.field.isin(SYN.get(c, [c]))].cell.tolist(); assert len(v) <= 1, (p.key, c, len(v))
        row[c] = v[0] if v else "NR"
    row.update({"reason_for_set": p.reason_and_attributes, "rules_failed": p.rules_failed, "rules_not_determinable": p.rules_not_determinable,
                "b_scope": p.b_scope, "identity_screened": ids.get(p.key, "not in the atlas")})
    rows.append(row)
out = pd.DataFrame(rows); assert len(out) == 44 and out.panel.is_unique
assert set(COLS) <= set(out.columns) and len(COLS) == 17, "a column was lost (K11 defect: a trailing comment swallowed four names)"
f = R1 / "01_tables_out" / "2026-12-10_K12_reply-to-C18" / "ADDITIONAL_FILE_all_panels_fulltext.tsv"
out.to_csv(f, sep="\t", index=False); print(len(out), "rows ->", f); print((out == "NR").sum()[lambda s: s > 0].to_string())
