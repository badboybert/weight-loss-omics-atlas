"""Revision R1: over-representation analysis shared by P13 and P17 (one method, fixed in the analysis plan).
Hypergeometric upper tail; terms with 15-500 genes inside the stated universe; BH FDR across the terms tested,
per library and gene set. Gene sets: Enrichr libraries fetched once through gseapy, stored in gene_sets/.
"""
import datetime
import pandas as pd
from scipy import stats
from replib import HERE, bh

LIBS = {"GO_BP": "GO_Biological_Process_2025", "Reactome": "Reactome_Pathways_2024"}
from pathlib import Path
GS = HERE / "gene_sets"; GS.mkdir(exist_ok=True)


def library(name):
    f = GS / f"{name}.gmt"
    if not f.exists():
        import gseapy
        lib = gseapy.get_library(name=name, organism="Human")
        with open(f, "w", encoding="utf-8") as fh:
            for term, genes in sorted(lib.items()):
                fh.write("\t".join([term, ""] + sorted(set(genes))) + "\n")
        (GS / f"{name}.fetched.txt").write_text(f"Enrichr library {name}, fetched {datetime.date.today()} via gseapy.get_library\n")
    out = {}
    for line in open(f, encoding="utf-8"):
        p = line.rstrip("\n").split("\t"); out[p[0]] = set(p[2:])
    if len(out) < 500:
        raise ValueError(f"{name}: only {len(out)} terms read")
    return out


def ora(universe, sets):
    """universe: list of genes; sets: {label: set of input genes}. -> (table, per-library info)"""
    Uset = set(universe); rows = []; info = {}
    for lab, name in LIBS.items():
        lib = {t: s & Uset for t, s in library(name).items()}
        lib = {t: s for t, s in lib.items() if 15 <= len(s) <= 500}
        info[lab] = {"name": name, "terms_tested": len(lib), "universe_genes_in_any_term": len(set().union(*lib.values()))}
        for direction, inp in sets.items():
            inp = set(inp) & Uset; res = []
            for t, s in lib.items():
                k = len(s & inp)
                res.append({"library": lab, "direction": direction, "term": t, "term_genes_in_U12": len(s), "input_genes": len(inp),
                            "overlap": k, "expected": len(s) * len(inp) / len(Uset),
                            "p": float(stats.hypergeom.sf(k - 1, len(Uset), len(s), len(inp))),
                            "genes": ";".join(sorted(s & inp))})
            res = pd.DataFrame(res); res["fdr"] = bh(res.p.to_numpy()); rows.append(res)
    t = pd.concat(rows).sort_values(["library", "direction", "p"]); t["fold"] = t.overlap / t.expected
    return t, info
