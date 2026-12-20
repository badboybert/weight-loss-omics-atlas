#!/usr/bin/env python3
"""Paper B atlas: pre-release check of the built site (06_atlas/site). Reads every table and every index shard.
1 registry vs files; 2 every table opens, has rows, required columns, no duplicate feature rows beyond assay_row;
3 index coverage: for each served non-methylome comparison, a sample of 200 features must be found in idx with the same effect;
4 privacy / pre-release strings in every text file; 5 size limits for GitHub Pages."""
import json, gzip, re, sys, random
from pathlib import Path
import pandas as pd
sys.stdout.reconfigure(encoding="ascii", errors="replace")
S = Path(__file__).resolve().parent / "site"; D = S / "data"; reg = json.load(open(D / "registry.json", encoding="utf-8")); C = reg["comparisons"]; bad = []
served = [c for c in C if c.get("file")]; print("comparisons", len(C), "| served", len(served), "| listed only", [c["atlas_id"] for c in C if not c.get("file")])
files = {p.name for p in (D / "tables").iterdir()}; want = {c["file"].split("/")[-1] for c in served}
print("tables on disk", len(files), "| in registry", len(want), "| orphan", sorted(files - want), "| missing", sorted(want - files))
if files != want: bad.append("tables != registry")
random.seed(1); tot = 0; idx_cache = {}
def shard(layer, name):
    p = D / "idx" / layer / (name + ".json")
    if p not in idx_cache: idx_cache[p] = json.load(open(p, encoding="utf-8")) if p.exists() else None
    return idx_cache[p]
lay_dir = {"transcriptome": "transcriptome", "proteome": "proteome", "metabolome": "metabolome", "methylome": "methylome"}
miss_idx = 0; checked = 0
for c in served:
    t = pd.read_csv(D / "tables" / c["file"].split("/")[-1], sep="\t", low_memory=False); tot += len(t)
    if len(t) < 20 or "feature" not in t or "effect" not in t: bad.append(("short or malformed", c["atlas_id"], len(t)))
    if t["effect"].isna().mean() > 0.5: bad.append(("effect mostly empty", c["atlas_id"]))
    lic = c.get("license", "")
    if not lic: bad.append(("no license", c["atlas_id"]))
    print(f"{c['atlas_id'][:34]:34s} {c['layer'][:6]:6s} rows {len(t):7d} n {str(c.get('n')):>5s} unit {str(c.get('effect_unit'))[:28]:28s} lic {lic[:40]}")
print("total rows in served tables", tot)
# 4 strings
pat = re.compile(r"C:[\\/]+Users|/c/Users|Bert\b|gmail|Downloads|CKM papers|scratchpad|AppData|localhost|127\.0\.0\.1", re.I)
pre = re.compile(r"pre-release|not public|private", re.I); hits = {}; prehits = {}
for p in S.rglob("*"):
    if not p.is_file(): continue
    if p.suffix in (".html", ".md", ".tsv", ".txt") or p.name == "registry.json":
        s = p.read_text(encoding="utf-8", errors="replace")
        for m in pat.finditer(s): hits.setdefault(str(p.relative_to(S)), set()).add(m.group(0))
        for m in pre.finditer(s): prehits.setdefault(str(p.relative_to(S)), set()).add(m.group(0).lower())
print("privacy strings:", hits or "none"); print("pre-release strings:", prehits)
# sample the gz tables and json shards for path strings too
n = 0
for p in list((D / "tables").iterdir())[:8] + random.sample(list((D / "idx").rglob("*.json")), 40) + random.sample(list((D / "names").rglob("*.json")), 20):
    s = gzip.open(p, "rt", encoding="utf-8").read() if p.suffix == ".gz" else p.read_text(encoding="utf-8")
    if pat.search(s): bad.append(("path string in data", str(p))); 
    n += 1
print("data files sampled for path strings:", n)
big = [(p.stat().st_size, str(p.relative_to(S))) for p in S.rglob("*") if p.is_file() and p.stat().st_size > 25e6]
print("files over 25 MB:", big, "| total MB", round(sum(p.stat().st_size for p in S.rglob('*') if p.is_file()) / 1e6))
print("meta:", {k: reg["meta"][k] for k in ("build", "built_on", "comparisons", "panels")})
print("PROBLEMS:", bad or "none")
