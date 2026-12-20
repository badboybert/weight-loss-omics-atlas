#!/usr/bin/env python
"""Set the PDF author on the draft figures (cairo writes none) and report page size and text sizes."""
import fitz, glob, os
for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "Fig*_draft.pdf"))):
    d = fitz.open(f); m = d.metadata; m.update({"author": "Bertrand Chin-Ming Tan", "creator": "R ggplot2 (cairo)", "title": os.path.basename(f)[:-4]}); d.set_metadata(m)
    p = d[0]; sz = sorted({round(s["size"], 1) for b in p.get_text("dict")["blocks"] for l in b.get("lines", []) for s in l["spans"]})
    print(os.path.basename(f), round(p.rect.width / 72 * 25.4), "x", round(p.rect.height / 72 * 25.4), "mm; chars", len(p.get_text()), "; sizes", sz)
    d.saveIncr()
