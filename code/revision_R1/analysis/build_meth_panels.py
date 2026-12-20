#!/usr/bin/env python3
"""Revision R1, P3 / P3' / P4': blood methylation panels rebuilt at participant level from the beta matrices.

Per panel: within-person change in beta (post - pre) per CpG and participant.
  directplus  MED + green-MED arms only (HDG control arm out); individual 282 out (baseline array is another
              person's DNA, pass 4)
  central     all 120 (four active arms); the 40 people also in DIRECT-PLUS are flagged in the pair list
  drift2      baseline vs 3 months; four arrays repeat another column's name in the deposit and are averaged
              with their twin (treated as technical replicates)
  leipzig     individuals 11 and 2 out (unusable post arrays); individual 8's two arrays swapped in time (pass 4)
Outputs in panels_meth/: <panel>.delta.npy (float32, CpG x participant), <panel>.cpgs.txt, <panel>.pairs.tsv,
and effects_meth/<panel>.tsv (cpg, mean_change, sd_change, n, t, p, q, base_mean, base_sd).
CpGs kept if measured in >= 90 % of pairs. Resumable: a panel whose effect table exists is skipped.
"""
import gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
M = HERE.parents[2] / "data" / "methylation"
OUTP, OUTE = HERE / "panels_meth", HERE / "effects_meth"
OUTP.mkdir(exist_ok=True); OUTE.mkdir(exist_ok=True)


def read_header(f):
    with gzip.open(f, "rt") as fh:
        return [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")]


def dedup(header):
    """Repeated column names (DRIFT2 technical replicates) get #2, #3 ... so every column can be addressed."""
    seen, out = {}, []
    for h in header:
        seen[h] = seen.get(h, 0) + 1
        out.append(h if seen[h] == 1 else f"{h}#{seen[h]}")
    return out


def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def pairs_directplus():
    s = pd.read_csv(M / "directplus_e12527" / "blood_samplesheet.tsv", sep="\t", dtype=str)
    w = s.pivot(index="individual", columns="time", values="basename").rename(columns={"0": "pre", "18": "post"})
    w["arm"] = s.drop_duplicates("individual").set_index("individual")["diet"]
    assert len(w) == 256 and w.notna().all().all()
    w = w[w["arm"].isin(["MED", "greenMED"]) & (w.index != "282")]
    return w.reset_index().rename(columns={"individual": "participant"}), M / "directplus_e12527" / "directplus_blood_betas.tsv.gz"


def pairs_central():
    s = pd.read_csv(M / "central_e8956" / "blood_samplesheet.tsv", sep="\t", dtype=str)
    w = s.pivot(index="individual", columns="time", values="basename").rename(columns={"0": "pre", "18": "post"})
    shared = {m["central_individual"] for m in json.load(open(HERE.parent / "03_ledger" / "cohort_table_work" / "pass4_T2_matches.json"))}
    assert len(w) == 120 and len(shared) == 40 and shared <= set(w.index)
    w["arm"] = "active"; w["in_directplus"] = [i in shared for i in w.index]
    return w.reset_index().rename(columns={"individual": "participant"}), M / "central_e8956" / "central_blood_betas.tsv.gz"


def pairs_leipzig():
    s = pd.read_csv(M / "leipzig_e13564" / "blood_samplesheet.tsv", sep="\t", dtype=str)
    w = s.pivot(index="individual", columns="timepoint", values="basename")[["pre", "post"]]
    assert len(w) == 18
    w.loc["8", ["pre", "post"]] = w.loc["8", ["post", "pre"]].to_numpy()
    w = w.drop(index=["11", "2"]); w["arm"] = "bariatric"
    return w.reset_index().rename(columns={"individual": "participant"}), M / "leipzig_e13564" / "leipzig_blood_betas.tsv.gz"


def pairs_drift2():
    f = M / "GSE240184_betasGEO.txt.gz"
    d = {}
    for c in dedup(read_header(f))[1:]:
        m = re.match(r"^(\d+)(BL|T3M)(#\d+)?$", c)
        if m:
            d.setdefault(m.group(1), {}).setdefault("pre" if m.group(2) == "BL" else "post", []).append(c)
    w = pd.DataFrame([{"participant": k, "pre": ";".join(v["pre"]), "post": ";".join(v["post"])}
                      for k, v in d.items() if len(v) == 2]); w["arm"] = "behavioral"
    return w, f


PANELS = {"directplus": pairs_directplus, "central": pairs_central, "leipzig": pairs_leipzig, "drift2": pairs_drift2}


def build(name):
    if (OUTE / f"{name}.tsv").exists():
        print(name, "exists, skipped", flush=True); return
    pr, f = PANELS[name]()
    pre = [x.split(";") for x in pr["pre"]]; post = [x.split(";") for x in pr["post"]]
    used = [c for g in pre + post for c in g]
    assert pr["participant"].is_unique and len(used) == len(set(used))
    header = dedup(read_header(f))
    missing = [c for c in used if c not in header]
    assert not missing, (name, missing[:5], header[:5])
    idc = header[0]; n = len(pr)
    print(name, "pairs", n, pr["arm"].value_counts().to_dict(), flush=True)
    ids, D, bm, bs = [], [], [], []
    rd = pd.read_csv(f, sep="\t", header=0, names=header, usecols=[idc] + used, chunksize=40000, index_col=0)
    for k, ch in enumerate(rd):
        a, b = (np.column_stack([ch[g].to_numpy(np.float32).mean(axis=1) for g in grp]) for grp in (pre, post))
        ids += list(ch.index.astype(str)); D.append(b - a)
        with np.errstate(all="ignore"):
            bm.append(np.nanmean(a, axis=1)); bs.append(np.nanstd(a, axis=1, ddof=1))
        if k % 5 == 0:
            print(name, "rows", len(ids), flush=True)
    D = np.vstack(D); bm = np.concatenate(bm); bs = np.concatenate(bs)
    cnt = (~np.isnan(D)).sum(axis=1); keep = cnt >= 0.9 * n
    D, ids, bm, bs, cnt = D[keep], np.array(ids)[keep], bm[keep], bs[keep], cnt[keep]
    assert len(set(ids)) == len(ids)
    m = np.nanmean(D, axis=1, dtype=np.float64); sd = np.nanstd(D, axis=1, ddof=1, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(sd > 0, m / (sd / np.sqrt(cnt)), 0.0)
    p = 2 * stats.t.sf(np.abs(t), cnt - 1)
    np.save(OUTP / f"{name}.delta.npy", D); pd.Series(ids).to_csv(OUTP / f"{name}.cpgs.txt", index=False, header=False)
    pr.to_csv(OUTP / f"{name}.pairs.tsv", sep="\t", index=False)
    pd.DataFrame({"cpg": ids, "mean_change": m, "sd_change": sd, "n": cnt, "t": t, "p": p, "q": bh(p),
                  "base_mean": bm, "base_sd": bs}).to_csv(OUTE / f"{name}.tsv", sep="\t", index=False)
    print(name, "done: CpGs", len(ids), "FDR<0.05", int((bh(p) < 0.05).sum()), flush=True)


if __name__ == "__main__":
    for nm in (sys.argv[1:] or list(PANELS)):
        build(nm)
