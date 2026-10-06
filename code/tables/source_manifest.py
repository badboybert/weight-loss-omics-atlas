#!/usr/bin/env python
"""Source-data manifest for Paper B — ONE implementation, used by build_gm_package.py (package copy) and written
canonically to manuscript/figures/source_data/source_data_manifest.tsv (mirrored into the deposit by sync_repo.py).

Moved out of build_gm_package.py on 2026-10-06: the manifest could only be produced by a full package build, which
rmtree's the package before its staleness gate, so the code deposit could not be refreshed without rebuilding the
submission package. The logic below is the builder's, unchanged except that the shipped-file list is computed from
the canonical sources (SHIPPED_SOURCES) instead of being read back from the package directory, and render_F1.R is a
writer (it now emits F1b/F1d).

The Availability statement promises "a manifest naming the script that generates each" panel file. The writers are
the prep_*.py panels plus a few render scripts that also emit their own data, and the src/ engines for the
supplementary-table TSVs. Their write idioms are scanned so the mapping cannot silently drift, and every
plotted-panel file must have a named generator or the manifest refuses to build.

Usage: python source_manifest.py [--check]   (--check: exit 1 if the canonical file is out of date; writes nothing)"""
import glob, os, re, sys

SIG = os.path.dirname(os.path.abspath(__file__))
MAN = os.path.join(SIG, "manuscript"); FIG = os.path.join(MAN, "figures"); SD = os.path.join(FIG, "source_data")
RES = os.path.join(SIG, "results")
CANONICAL = os.path.join(SD, "source_data_manifest.tsv")

def shipped_sources():
    """(source path, shipped name) for every file the package ships in 06_source_data."""
    out = [(f, os.path.basename(f)) for f in sorted(glob.glob(os.path.join(SD, "*.csv")))]
    out.append((os.path.join(RES, "causal_status_effect.tsv"), "causal_status_effect.tsv"))          # Suppl. Table 14
    for f in ("determinant_meta_wlonly.tsv", "context_wlonly.tsv"):                                     # Suppl. Table 15
        out.append((os.path.join(RES, "sensitivity_wlonly", f), f))
    for f in ("restoration_uncertainty.tsv", "between_context_spread.tsv", "restoration_uncertainty_summary.json"):
        out.append((os.path.join(RES, "restoration_uncertainty", f), f))                                # Suppl. Table 16 / Fig 4b
    return out

_PY_W = re.compile(r"""(?:to_csv|to_json)\(\s*os\.path\.join\([^,]+,\s*f?['"]([\w./{}-]+\.(?:csv|tsv|json))['"]""")
_PY_J = re.compile(r"""open\(\s*os\.path\.join\([^,]+,\s*f?['"]([\w./{}-]+\.json)['"]""")
_R_W = re.compile(r"""(?:write\.csv|fwrite|write_tsv)\([\s\S]*?file\.path\(SD,\s*f?['"]([\w./{}-]+\.(?:csv|tsv))['"]""")

def _gen_matchers():
    out = []
    writers = (glob.glob(os.path.join(FIG, "prep_*.py"))
               + [os.path.join(FIG, s) for s in ("render_F1.R", "render_F2.R", "render_S7.R", "render_S8.R")]
               + [os.path.join(SIG, "src", s) for s in ("restoration_uncertainty.py",
                  "determinant_sensitivity_wlonly.py", "context_sensitivity_wlonly.py")])
    for w in writers:
        if not os.path.exists(w):
            continue
        txt = open(w, encoding="utf-8").read(); rel = os.path.relpath(w, SIG).replace("\\", "/")
        for tmpl in set(_PY_W.findall(txt)) | set(_PY_J.findall(txt)) | set(_R_W.findall(txt)):
            rx = "^" + re.sub(r"\\\{[^}]*\\\}", "[^/]+", re.escape(os.path.basename(tmpl))) + "$"
            out.append((re.compile(rx), rel))
    # (F3*.csv: prep_F3_data.py, found by the scan above; render_F3.py was retired 2026-10-06)
    return out

_GEN_EXPLICIT = {  # verified writers the os.path.join idiom scan does not reach, or files with no in-tree generator
    "causal_status_effect.tsv": "src/causal_status_effect.py",           # writes via a S('results/...') path helper
    "per_mark_atlas.parquet": "src/build_per_mark_atlas.py",
    "between_context_spread.tsv": "(precomputed restoration intermediate; no generating script in this release)",
}
_BACKS = {
    "causal_status_effect.tsv": "Supplementary Table 14 (genetic causal-status effect sizes)",
    "restoration_uncertainty.tsv": "Supplementary Table 16 + the Figure 4b not-distinguishable-from-chance flags",
    "restoration_uncertainty_summary.json": "Supplementary Table 16 (restoration-uncertainty summary)",
    "between_context_spread.tsv": "restoration between-context spread (supporting Supplementary Table 16 / Fig. 4b)",
    "determinant_meta_wlonly.tsv": "Supplementary Table 15 (weight-loss-only determinant sensitivity)",
    "context_wlonly.tsv": "Supplementary Table 15 (weight-loss-only tissue/variance-partition sensitivity)",
}

def manifest_text():
    gm = _gen_matchers()
    def gen_for(fn):
        hits = sorted({rel for rx, rel in gm if rx.match(fn)})
        if len(hits) > 1:
            raise SystemExit(f"REFUSING TO BUILD — source-data file {fn!r} has >1 candidate generator: {hits}")
        return hits[0] if hits else _GEN_EXPLICIT.get(fn)
    panel = re.compile(r"(F\d|ED\d|S\d)")
    rows, miss = [], []
    for fn in sorted(name for _, name in shipped_sources()):
        g = gen_for(fn)
        if g is None and panel.match(fn):
            miss.append(fn)
        rows.append((fn, _BACKS.get(fn, fn.split("_")[0]), g or "n/a"))
    if miss:
        raise SystemExit("REFUSING TO BUILD — plotted-panel source-data file(s) without a named generating "
                         "script (the Availability statement promises one): " + ", ".join(miss))
    # per_mark_atlas is deposited (not shipped in 06_source_data) but named in the manifest for provenance
    rows.append(("per_mark_atlas.parquet", "deposited with the analysis code under doi:10.5281/zenodo.21988803 (over the "
                 "20 MB additional-file limit) as supplementary_tables/per_mark_atlas.parquet; the 207 MB TSV is not bundled and "
                 "regenerates from the script",
                 _GEN_EXPLICIT["per_mark_atlas.parquet"]))
    return "file\tbacks_panel\tgenerating_script\n" + "\n".join(f"{f}\t{b}\t{g}" for f, b, g in rows) + "\n"

if __name__ == "__main__":
    missing = [s for s, _ in shipped_sources() if not os.path.isfile(s)]
    if missing:
        raise SystemExit("source_manifest: missing shipped source file(s): " + ", ".join(missing))
    txt = manifest_text()
    cur = open(CANONICAL, encoding="utf-8", newline="").read() if os.path.exists(CANONICAL) else None
    if "--check" in sys.argv:
        print("source_manifest --check:", "current" if cur == txt else "OUT OF DATE")
        sys.exit(0 if cur == txt else 1)
    open(CANONICAL, "w", encoding="utf-8", newline="").write(txt)
    print(f"source_manifest: wrote {CANONICAL} ({txt.count(chr(10)) - 1} rows)")
