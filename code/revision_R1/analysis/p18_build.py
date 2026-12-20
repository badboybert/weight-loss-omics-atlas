#!/usr/bin/env python3
"""Revision R1, P18 (GSE197285, Schutte 2022): build the panel. Pre-specification: DECISIONS.md, P18.
Fasted arrays only. One probe per gene by highest baseline mean (probes whose GEO gene_assignment names exactly
one symbol). Identity screen: expression sex against the label and across a participant's arrays; partner match
(method of identity_check2.py). Writes panels/gse197285_adipose.*, effects pairs per arm, p18_identity.tsv.
No core gene and no test statistic is computed here.
"""
import re, json
import numpy as np, pandas as pd
from build_panels import read_series_matrix, to_genes, RAW, PAN, EFF, HERE

expr, sm = read_series_matrix(RAW / "GSE197285" / "GSE197285_series_matrix.txt.gz")
sm = sm.rename(columns={"subject_id": "participant", "Sex": "sex"})
sm["visit"] = sm["moment of adipose tissue sampling"].map({"0 weeks (baseline)": "baseline", "12 weeks after intervention": "end_wl"})
sm["state"] = sm["time of adipose tissue sampling"].map({"0 hours (before/fasted)": "fasted", "4 hours after a mixed-meal challenge (postprandial)": "postprandial"})
sm["arm"] = sm["specification intervention diet"].map({"25% energy restricted (ER), low nutrient quality": "ER_low_quality",
            "25% energy restricted (ER), high nutrient quality": "ER_high_quality", "habitual diet": "control"})
assert sm[["visit", "state", "arm"]].notna().all().all()
p2s = {}; intab = False
with open(RAW / "GPL17692_full.txt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("!platform_table_end"): break
        if line.startswith("ID\t"): intab = True; continue
        if intab:
            p = line.split("\t")
            syms = {x.split(" // ")[1].strip() for x in p[7].split(" /// ") if x.count(" // ") >= 1}
            syms.discard("---")
            if len(syms) == 1: p2s[p[0]] = syms.pop()
assert len(p2s) > 15000, len(p2s)
fa = sm[sm.state == "fasted"].copy()
g_all = to_genes(expr, p2s, fa[fa.visit == "baseline"]["sample"])

# identity screen on all 288 arrays
sexg = [x for x in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"] if x in g_all.index]
ys = g_all.loc[sexg].mean(); cut = (ys[sm.set_index("sample").sex == "Male"].median() + ys[sm.set_index("sample").sex == "Female"].median()) / 2
sm["expr_sex"] = np.where(ys.loc[sm["sample"]].to_numpy() > cut, "Male", "Female")
X = g_all[fa["sample"]].copy()
for v, idx in fa.groupby("visit").groups.items():
    c = fa.loc[idx, "sample"]; X[c] = X[c].sub(X[c].mean(axis=1), axis=0)
X = X.drop(index=[x for x in sexg + ["XIST", "TSIX"] if x in X.index])
top = X.var(axis=1).sort_values(ascending=False).index[:2000]
R = np.corrcoef(X.loc[top].to_numpy(float).T); R = pd.DataFrame(R, index=fa["sample"].values, columns=fa["sample"].values)
rows = []
for pid, s in fa.groupby("participant"):
    pre, post = s[s.visit == "baseline"]["sample"], s[s.visit == "end_wl"]["sample"]
    allp = sm[sm.participant == pid]
    r = {"participant": pid, "arm": s.arm.iloc[0], "n_arrays": len(allp), "label_sex": allp.sex.iloc[0],
         "expr_sex_values": "/".join(sorted(set(allp.expr_sex))), "sex_ok": set(allp.expr_sex) == {allp.sex.iloc[0]}}
    if len(pre) == 1 and len(post) == 1:
        a, b = pre.iloc[0], post.iloc[0]; others = fa[fa.visit == "end_wl"]["sample"]
        r["r_partner"] = R.loc[a, b]; r["partner_rank"] = int((R.loc[a, others] > R.loc[a, b]).sum() + 1)
    rows.append(r)
idt = pd.DataFrame(rows); idt.to_csv(HERE / "p18_identity.tsv", sep="\t", index=False)
bad = idt[(~idt.sex_ok) | (idt.partner_rank != 1) | idt.r_partner.isna()]
print("participants", len(idt), "| sex mismatch", int((~idt.sex_ok).sum()))
i2 = pd.read_csv(HERE / "p18_identity2.tsv", sep="\t")      # four-array screen; rule in DECISIONS.md (P18 identity rule)
fail = set(i2[(i2.rank_top2000 > 1) & (i2.rank_fixed > 1)].participant); strict = set(i2[(i2.rank_top2000 == 1) & (i2.rank_fixed == 1)].participant)
assert idt.sex_ok.all()
g = g_all[fa["sample"].tolist()]
g.astype("float32").to_parquet(PAN / "gse197285_adipose.expr.parquet"); fa.to_csv(PAN / "gse197285_adipose.samples.tsv", sep="\t", index=False)
out = {}
SETS = {"": lambda p: p not in fail, "_all": lambda p: True, "_strict": lambda p: p in strict}
for name, arms, ok in [(n + suf, a, f) for n, a in {"baseline_to_end": ["ER_low_quality", "ER_high_quality"], "baseline_to_end_control": ["control"]}.items() for suf, f in SETS.items()]:
    s = fa[fa.arm.isin(arms) & fa.participant.map(ok)]
    pre = s[s.visit == "baseline"].set_index("participant")["sample"]; post = s[s.visit == "end_wl"].set_index("participant")["sample"]
    ids = sorted(set(pre.index) & set(post.index))
    pr = pd.DataFrame({"participant": ids, "pre": pre.loc[ids].values, "post": post.loc[ids].values, "arm": s.drop_duplicates("participant").set_index("participant").arm.loc[ids].values})
    pr.to_csv(EFF / f"gse197285_adipose__{name}.pairs.tsv", sep="\t", index=False); out[name] = pr.arm.value_counts().to_dict()
out.update({"genes": len(g), "probes_one_symbol": len(p2s), "sex": fa.drop_duplicates("participant").groupby("arm").sex.value_counts().to_dict().__repr__()})
json.dump(out, open(HERE / "p18_build.json", "w"), indent=1); print(out)
