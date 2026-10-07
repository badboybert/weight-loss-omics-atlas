#!/usr/bin/env python
"""Assemble the BMC Medical Genomics submission package (transfer from Genome Medicine, 2026-10) into 'submission package v12/' (snapshot COPIES;
canonical files in manuscript/ untouched). GM layout: manuscript + cover/declarations +
main figures + main tables (Table 1 + Table 2) + Additional files (numbered by first citation in the body:
1 supp-table workbook, 5 STROBE-MR, 2-4 and 6-11 supp figures; the per-mark atlas is deposited, not shipped) + source data (per-panel CSVs + the
causal-status effect-size table backing Supplementary Table 14) + author-todo.
Re-run to regenerate."""
import os, re, shutil, glob, subprocess, sys
SIG = os.path.dirname(os.path.abspath(__file__))
MAN = os.path.join(SIG, "manuscript"); FIG = os.path.join(MAN, "figures"); SD = os.path.join(FIG, "source_data")
RES = os.path.join(SIG, "results")
PKG = os.path.join(SIG, "submission package v12")
# (no PKG_PREV: _author_todo is generated from its canonical source in manuscript/_author_todo — see below)
# The old package is removed only AFTER the staleness and content gates below pass: removing it first meant a
# refused build had already deleted the last good package (2026-10-07).
def cp(src, reldst):
    dst = os.path.join(PKG, reldst); os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(src): shutil.copy2(src, dst); return True
    print("  MISSING:", src); return False
def wr(rel, text):
    p = os.path.join(PKG, rel); os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w", encoding="utf-8").write(text)

README_V5 = """# Submission package v12 - BMC Medical Genomics (transfer from Genome Medicine)

**Manuscript:** *A multi-omic atlas reveals context-dependent molecular reversibility after weight loss and cardiometabolic intervention*
**Target journal:** BMC Medical Genomics (BMC / Springer Nature), Research article, by transfer from Genome Medicine.
**Companion:** the companion study is a public medRxiv preprint (doi:10.64898/2026.07.27.26358659), cited as reference [17].

> Snapshot copies. Canonical working files stay in `signature-pivot/manuscript/` and `signature-pivot/results/` - nothing moved. Regenerate via `signature-pivot/build_gm_package.py`.
> Author-metadata placeholders are listed in `_author_todo/`.

**Display items:** 6 main figures + 2 main tables (Word tables in the manuscript) + 11 additional files + 16 supplementary-table sheets.

## Upload set (the "(upload)" folder holds exactly these files)
| Folder | Files |
|---|---|
| `01_manuscript/` | `MANUSCRIPT.docx` (title page, structured Abstract, Keywords, Background, Methods, Results, Discussion, Conclusions, List of abbreviations, Declarations, References, figure legends, Tables 1-2 as Word tables with titles above and legends below, Additional files section; 6 main figures embedded) |
| `02_cover_declarations/` | `COVER_LETTER_ONLY.docx` - the cover letter for the portal's cover-letter field |
| `03_main_figures/` | `Figure_1.pdf`-`Figure_6.pdf` (one composite vector file per figure) |
| `05_additional_files/` | One file per additional file, numbered in order of first citation in the body: **Additional file 1** = the supplementary-table workbook (`.xlsx`; S1-S16 plus machine-readable Tables 1-2 and their registry, proteome and heterogeneity sheets); **Additional file 5** = STROBE-MR reporting checklist (`.docx`); **Additional files 2-4 and 6-11** = supplementary figures (`.pdf`). The per-mark atlas is NOT an additional file: at 35.81 MiB it is over the 20 MB limit and is deposited with the code under doi:10.5281/zenodo.21988803 |

## Full package only (not uploaded)
- `01_manuscript/MANUSCRIPT.md` and the `.md` copies in `02_cover_declarations/` (plain-text sources of the uploaded files)
- `02_cover_declarations/DECLARATIONS` (the Declarations are inside the manuscript) and `COVER_LETTER_AND_TITLE_PAGE` (letter plus a title page, for filling the portal's author/affiliation fields)
- `06_source_data/` - per-panel machine-readable CSVs (one per plotted panel) + `causal_status_effect.tsv` (source for Supplementary Table 14) + manifest + provenance; the same files are in the Zenodo deposit
- `_author_todo/` - `AUTHOR_ACTION_FLAGS`, `PRESUBMISSION_TODO`, `CITATIONS_RESOLVED`

## Format notes
- **Structured abstract** (Background/Methods/Results/Conclusions) + keywords.
- Section order with **Methods in the middle**; standalone **Conclusions**; **List of abbreviations**; Declarations in the BMC order.
- **No Extended Data tier** - former ED figures and the revision figures are supplementary-figure Additional files (2-4, 6-11); ED Table 1 promoted to main **Table 2**.
- **References: numbered Vancouver by order of appearance**, contiguous, all cited.
- STROBE-MR checklist supplied (Additional file 5).

## Status
Corresponding author Bertrand Chin-Ming Tan (ORCID 0000-0002-2218-7115); funding grants filled (NSTC 112-2320-B-182-011-MY3; 114-2320-B-182-013-MY3; CGMH CMRPD1P0221; BMRP960); data accessions incl. PXD009348.
Author-metadata fields (co-author list / ORCIDs / CRediT roles) remain author-pending - see `_author_todo/`.
"""

# ---------------------------------------------------------------------------------------------------
# STALENESS GATE. The package is a snapshot of generated files, so it can ship outputs that are older
# than the code that makes them: this happened — build_tables.py was corrected and the package, built
# earlier, kept copying the PREVIOUS workbook, so a fixed verdict rule shipped unfixed. Nothing in the
# copy step can notice that. Fail loudly instead of snapshotting stale bytes.
def _stale(out, srcs):
    if not os.path.exists(out): return f"MISSING OUTPUT {out}"
    o = os.path.getmtime(out)
    old = [s for s in srcs if os.path.exists(s) and os.path.getmtime(s) > o]
    return f"{os.path.basename(out)} is OLDER than {[os.path.basename(x) for x in old]}" if old else None
_checks = [
    (os.path.join(MAN, "tables", "Paper_B_Tables.xlsx"), [os.path.join(MAN, "tables", "build_tables.py")]),
    (os.path.join(MAN, "MANUSCRIPT_GM.docx"), [os.path.join(MAN, "MANUSCRIPT_GM.md")]),
    (os.path.join(MAN, "DECLARATIONS_GM.docx"), [os.path.join(MAN, "DECLARATIONS_GM.md")]),
    (os.path.join(MAN, "COVER_LETTER_GM.docx"), [os.path.join(MAN, "COVER_LETTER_GM.md")]),
    (os.path.join(MAN, "COVER_LETTER_ONLY.md"), [os.path.join(MAN, "COVER_LETTER_GM.md")]),
    (os.path.join(MAN, "COVER_LETTER_ONLY.docx"), [os.path.join(MAN, "COVER_LETTER_ONLY.md")]),
    (os.path.join(MAN, "STROBE_MR_CHECKLIST_GM.docx"), [os.path.join(MAN, "STROBE_MR_CHECKLIST_GM.md")]),
] + [(os.path.join(FIG, f"Figure_{n}.png"), [os.path.join(FIG, f"render_F{n}.R")]) for n in range(1, 7)] \
  + [(os.path.join(FIG, f"Figure_ED{n}.png"), [os.path.join(FIG, f"render_ED{n}.R")]) for n in range(1, 7)] \
  + [(os.path.join(FIG, f"Figure_S{n}.png"), [os.path.join(FIG, f"render_S{n}.R")]) for n in (7, 8, 9)]
_stale_msgs = [m for m in (_stale(o, s) for o, s in _checks) if m]
if _stale_msgs:
    raise SystemExit("REFUSING TO BUILD — regenerate these first, the package would ship stale bytes:\n  "
                     + "\n  ".join(_stale_msgs))
# ---------------------------------------------------------------------------------------------------
# CONTENT GATE. The staleness gate catches OUT-OF-DATE bytes; this catches WRONG bytes. Round 7 item 3:
# the Methods sentence shipped "19 analysed panels" over an enumeration of 13, contiguous and internally
# consistent but untrue. Refuse to package a Methods transcriptome enumeration that has drifted from the
# ANALYZED transcriptome set in results/panel_manifest_full.tsv (the check self-tests with --self-test).
_pc = subprocess.run([sys.executable, os.path.join(SIG, "qa", "check_methods_panels.py")],
                     capture_output=True, text=True)
if _pc.returncode != 0:
    raise SystemExit("REFUSING TO BUILD — Methods panel enumeration drifted from the manifest:\n"
                     + _pc.stdout + _pc.stderr)
# ---------------------------------------------------------------------------------------------------
if os.path.isdir(PKG): shutil.rmtree(PKG)

for d in ["01_manuscript","02_cover_declarations","03_main_figures",
          "05_additional_files","06_source_data","_author_todo"]:
    os.makedirs(os.path.join(PKG, d), exist_ok=True)

# 01 manuscript
cp(os.path.join(MAN,"MANUSCRIPT_GM.docx"), "01_manuscript/MANUSCRIPT.docx")
cp(os.path.join(MAN,"MANUSCRIPT_GM.md"),   "01_manuscript/MANUSCRIPT.md")
# 02 cover + declarations
for f,dst in [("COVER_LETTER_GM","COVER_LETTER_AND_TITLE_PAGE"),("DECLARATIONS_GM","DECLARATIONS")]:
    cp(os.path.join(MAN,f+".docx"), f"02_cover_declarations/{dst}.docx")
    cp(os.path.join(MAN,f+".md"),   f"02_cover_declarations/{dst}.md")
# Letter-only version for the portal's cover-letter field: the combined file appends a title page the
# manuscript already carries in full, so uploading it makes the editor read a duplicate before the
# letter. Derived from the same .md by manuscript/split_cover_letter.py, so the two cannot diverge.
cp(os.path.join(MAN,"COVER_LETTER_ONLY.docx"), "02_cover_declarations/COVER_LETTER_ONLY.docx")
# 03 main figures: one composite vector file per figure (BMC). The PNG twins exist only to be embedded in the docx.
for n in range(1,7):
    if not cp(os.path.join(FIG,f"Figure_{n}.pdf"), f"03_main_figures/Figure_{n}.pdf"):
        raise SystemExit(f"Figure_{n}.pdf missing")
# 04/05 tables. The workbook ships ONCE, as Additional file 1.
#
# It used to be copied to BOTH 04_main_tables/ and 05_additional_files/, and round 6 caught the two
# files being byte-identical — two names for one object is two sources of truth for an editor to
# reconcile. Main Tables 1 and 2 are now Word table objects inside MANUSCRIPT.docx (generated from
# this same workbook by manuscript/sync_main_tables.py), so 04_main_tables/ has nothing left to hold
# and the workbook is purely supplementary.
cp(os.path.join(MAN,"tables","Paper_B_Tables.xlsx"), "05_additional_files/Additional_file_1_Supplementary_Tables.xlsx")
# 05 additional files, numbered in order of FIRST CITATION in the body (BMC: "cited in sequence"), one file per
# number (BMC: one upload per additional file; no .png/.md twins). AF_FIGS is the one map from render to number;
# qa_v11 P1/P4/L3 assert the body cites 1..11 in order and each number ships once, in its stated format.
AF_FIGS = {2: "ED4", 3: "ED2", 4: "ED5", 6: "ED1", 7: "S9", 8: "S8", 9: "ED3", 10: "S7", 11: "ED6"}
for af, fig in AF_FIGS.items():
    if not cp(os.path.join(FIG, f"Figure_{fig}.pdf"), f"05_additional_files/Additional_file_{af}_Figure.pdf"):
        raise SystemExit(f"Additional file {af}: Figure_{fig}.pdf missing")
cp(os.path.join(MAN,"STROBE_MR_CHECKLIST_GM.docx"), "05_additional_files/Additional_file_5_STROBE-MR_checklist.docx")
# The per-mark atlas is NOT shipped. At 35.81 MiB it exceeds the 20 MB per-additional-file limit;
# lossless recompression reaches only 32.3 MiB and a per-layer split still leaves the methylation
# layer at 29.6 MiB, so it is deposited with the analysis code under doi:10.5281/zenodo.21988803 and cited in
# "Availability of data and materials" instead. There is no Additional file 12.
# 06 source data — the shipped list and the manifest come from source_manifest.py (one implementation, shared
# with the canonical manuscript/figures/source_data/source_data_manifest.tsv that sync_repo.py deposits).
import source_manifest as _SM
for _src, _name in _SM.shipped_sources(): cp(_src, "06_source_data/" + _name)
_shipped_sd = sorted(os.path.basename(f) for f in glob.glob(os.path.join(PKG, "06_source_data", "*")))
assert _shipped_sd == sorted(n for _, n in _SM.shipped_sources()), "06_source_data differs from source_manifest.shipped_sources()"
wr("06_source_data/source_data_manifest.tsv", _SM.manifest_text())
wr("06_source_data/PROVENANCE.md",
   "# Source data provenance\n\n"
   "Per-panel machine-readable data for every main figure (F1-6) and every supplementary-figure Additional file, "
   "one CSV per plotted panel; file-name prefixes map to Additional files as "
   + ", ".join(f"{fig} = {af}" for af, fig in sorted(AF_FIGS.items(), key=lambda kv: kv[1])) + ". "
   "`causal_status_effect.tsv` is the source for Supplementary Table 14 (genetic causal-status effect sizes: "
   "raw group SMD, multivariable-adjusted, nominatable-universe, and standardized-anchor estimates on the nine causal transcripts). "
   "`determinant_meta_wlonly.tsv` and `context_wlonly.tsv` are the source for Supplementary Table 15 (true-weight-loss-only sensitivity: determinant meta and tissue/variance partition recomputed on diet/CR + bariatric panels only). "
   "The per-mark reversibility atlas (per_mark_atlas.parquet) is deposited with the analysis code under doi:10.5281/zenodo.21988803, "
   "not as an Additional file, because it exceeds the 20 MB per-file limit (the 207 MB TSV is not bundled and regenerates from code/analysis/build_per_mark_atlas.py). "
   "GSE199063 AceView novel transcripts excluded from gene-level analyses; adipose 2->5yr durability on annotated canonical gene symbols. "
   "Table values are in ../05_additional_files/Additional_file_1_Supplementary_Tables.xlsx. Accessions in ../02_cover_declarations/DECLARATIONS.md.\n")

# carry over author-todo (verbatim) from the previous package + README (updated for v3)
# _author_todo now has a CANONICAL source (manuscript/_author_todo) rather than being carried forward
# from the previous package: that indirection silently shipped an EMPTY directory the moment the previous
# package was archived, while README kept claiming three files. Assert, don't hope.
_todo = sorted(glob.glob(os.path.join(MAN, "_author_todo", "*")))
for f in _todo:
    cp(f, "_author_todo/"+os.path.basename(f))
_want = {"AUTHOR_ACTION_FLAGS.md", "PRESUBMISSION_TODO.md", "CITATIONS_RESOLVED.md"}
_got = set(os.listdir(os.path.join(PKG, "_author_todo")))
assert _got == _want, f"_author_todo mismatch: missing {_want-_got}, unexpected {_got-_want}"
wr("README_SUBMISSION.md", README_V5)

# ---------------------------------------------------------------------------
# CLEAN UPLOAD VARIANT. Excludes the internal _author_todo notes from the journal upload. The clean
# README is DERIVED from the same README_V5 string, never maintained as a second copy, and the
# derivation is asserted, so the two READMEs cannot drift apart.
# ---------------------------------------------------------------------------
UPLOAD = PKG + " (upload)"
if os.path.isdir(UPLOAD): shutil.rmtree(UPLOAD)
# BMC upload set only: no internal notes, no source data (deposited on Zenodo), no .md copies, no standalone
# Declarations or title-page letter (both are inside the manuscript / portal fields).
shutil.copytree(PKG, UPLOAD, ignore=shutil.ignore_patterns("_author_todo", "06_source_data", "*.md",
                                                           "DECLARATIONS.*", "COVER_LETTER_AND_TITLE_PAGE.*"))

# The upload README is the full README minus its "Full package only" section and the to-do pointer.
_full_only = README_V5.split("\n## Full package only")[1].split("\n## ")[0]
_clean = README_V5.replace("\n## Full package only" + _full_only, "")
_clean = "\n".join(l for l in _clean.split("\n") if "_author_todo" not in l and "AUTHOR_ACTION_FLAGS" not in l)
for _tok in ("_author_todo", "AUTHOR_ACTION_FLAGS", "06_source_data", "Full package only"):
    assert _tok not in _clean, f"clean README still mentions {_tok!r}"
assert len(_clean.split("\n")) < len(README_V5.split("\n")), "clean README derivation removed nothing"

# The line-strip above once emptied a whole section: the entire '## Status' body was a single line
# mentioning _author_todo, so the upload README ended on a bare heading. Assert that no heading in
# EITHER README is left without a body, and that neither carries the retired post-review framing.
def _check_readme(text, which):
    lines = text.split("\n")
    for i, l in enumerate(lines):
        if not l.startswith("#"):
            continue
        body = [b for b in lines[i+1:] if b.strip()]
        assert body and not body[0].startswith("#"), f"{which} README: section {l!r} has an empty body"
    for bad in ("post-review", "in response to peer review", "response-to-reviewers"):
        assert bad not in text, f"{which} README carries retired framing {bad!r} (the paper has never been reviewed)"
_check_readme(README_V5, "full")
_check_readme(_clean, "upload")
open(os.path.join(UPLOAD, "README_SUBMISSION.md"), "w", encoding="utf-8").write(_clean)

assert not os.path.isdir(os.path.join(UPLOAD, "_author_todo")), "_author_todo leaked into the upload variant"
_pkg_n = sum(len(f) for _, _, f in os.walk(PKG))
_upl_n = sum(len(f) for _, _, f in os.walk(UPLOAD))
_upl_files = sorted(os.path.relpath(os.path.join(d, f), UPLOAD).replace(os.sep, "/") for d, _, fs in os.walk(UPLOAD) for f in fs)
_upl_want = sorted(["README_SUBMISSION.md", "01_manuscript/MANUSCRIPT.docx", "02_cover_declarations/COVER_LETTER_ONLY.docx"]
                   + [f"03_main_figures/Figure_{n}.pdf" for n in range(1, 7)]
                   + ["05_additional_files/Additional_file_1_Supplementary_Tables.xlsx", "05_additional_files/Additional_file_5_STROBE-MR_checklist.docx"]
                   + [f"05_additional_files/Additional_file_{af}_Figure.pdf" for af in AF_FIGS])
assert _upl_files == _upl_want, f"upload set differs from the BMC upload list: extra {sorted(set(_upl_files)-set(_upl_want))}, missing {sorted(set(_upl_want)-set(_upl_files))}"

print("BMC package assembled:", PKG, f"({_pkg_n} files)")
print("clean upload variant:", UPLOAD, f"({_upl_n} files = README + 19 upload files)")
print("source_data CSVs:", len(_shipped_sd))

