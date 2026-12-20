#!/usr/bin/env python3
"""Revision R1: are a participant's samples one person? Second method, independent of the R check's.

The R check ranked genes by between-person ICC, which uses the deposited labels. Here the genes are fixed in
advance: common germline deletions and strong cis-eQTL genes whose expression is near on/off between people and
stable within a person (list below; none chosen from these data). A gene is used in a panel if its values fall
into two clusters (largest gap between sorted values >= 0.7 log2, each cluster >= 5 % of samples). For each
labelled within-person pair: `switches` = number of usable genes on opposite sides of the gap, and `sex_change`
from Y-linked genes. One person should show 0 switches. Flag: >= 2 switches, or a sex change.
(A first attempt that picked bimodal genes from the data without labels did not separate same-person from
different-person pairs and was dropped.)
Output: identity_check.tsv (all labelled pairs), identity_flags.tsv (flagged pairs).
"""
import numpy as np, pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANELS = ["gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose",
          "gse83452_liver"]
YG = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"]
ID = ["GSTM1", "GSTT1", "GSTT2", "GSTT2B", "UGT2B17", "HLA-DRB5", "HLA-DRB4", "HLA-DRB3", "HLA-DQA1", "HLA-DQA2",
      "HLA-DQB1", "ERAP2", "CHI3L2", "XRRA1", "LILRA3", "ZNF37BP", "PSPHP1", "NBPF20", "CYP2D6", "GSTM3", "THNSL2",
      "PEX6", "CRYBB2", "MX2", "PKHD1L1", "FAM118A", "ZNF890P", "C4A", "C4B", "KANSL1-AS1", "LRRC37A", "LRRC37A2",
      "ARL17B", "MAPT-AS1", "PWP2", "RPS26", "OAS1", "IRF5", "CCL3L3", "CCL3L1", "NLRP2", "ACCS", "POMZP3", "WBSCR23",
      "PSORS1C3", "HLA-C", "HLA-H", "HLA-L", "HLA-G", "ZFP57", "MICA", "MICB", "PRSS21", "SIGLEC14", "APOBEC3B",
      "LCE3C", "GSDMB", "ORMDL3", "TIMM10", "PILRB", "FCGR3B", "CES1P1", "UTS2", "CHURC1", "SPATA20", "PPIL3", "NDUFS5",
      "CPNE1", "C17orf97", "ATP5SL", "THEM4", "PTER", "WDR91", "FAM21B", "AMY1A", "LILRB3", "KIR3DL2", "KIR2DL4"]

rows = []
for p in PANELS:
    e = pd.read_parquet(HERE / "panels" / f"{p}.expr.parquet")
    s = pd.read_csv(HERE / "panels" / f"{p}.samples.tsv", sep="\t", dtype=str)
    s = s[s["sample"].isin(e.columns)]
    n = len(s); lo = max(int(0.05 * n), 2)
    yg = [g for g in YG if g in e.index]
    ys = e.loc[yg, s["sample"]].mean() if yg else None
    male = (ys > (ys.max() + ys.min()) / 2) if ys is not None and ys.max() - ys.min() > 2 else None
    calls = {}
    for g in [g for g in ID if g in e.index]:
        x = e.loc[g, s["sample"]].astype(float); v = np.sort(x.to_numpy()); gaps = np.diff(v)[lo - 1: n - lo]
        if len(gaps) and gaps.max() >= 0.7:
            cut = v[lo - 1 + int(np.argmax(gaps))] + gaps.max() / 2
            calls[g] = x > cut
    C = pd.DataFrame(calls, index=s["sample"].values)
    for pid, grp in s.groupby("participant"):
        ss = list(grp["sample"]); vis = dict(zip(grp["sample"], grp["visit"]))
        for i in range(len(ss)):
            for j in range(i + 1, len(ss)):
                a, b = ss[i], ss[j]; sw = C.columns[(C.loc[a] != C.loc[b]).to_numpy()].tolist()
                rows.append({"panel": p, "participant": pid, "a": a, "visit_a": vis[a], "b": b, "visit_b": vis[b],
                             "genes_usable": C.shape[1], "switches": len(sw), "switched_genes": ",".join(sw),
                             "sex_change": bool(male[a] != male[b]) if male is not None else False})
    w = pd.DataFrame([r for r in rows if r["panel"] == p])
    bad = w[(w.switches >= 2) | w.sex_change]
    print(f"{p}: samples {n}; usable genes {C.shape[1]} ({','.join(C.columns)}); labelled pairs {len(w)}; switches "
          f"distribution {w.switches.value_counts().sort_index().to_dict()}; flagged participants "
          f"{sorted(bad.participant.unique())}", flush=True)
w = pd.DataFrame(rows)
w.to_csv(HERE / "identity_check.tsv", sep="\t", index=False)
w[(w.switches >= 2) | w.sex_change].to_csv(HERE / "identity_flags.tsv", sep="\t", index=False)
