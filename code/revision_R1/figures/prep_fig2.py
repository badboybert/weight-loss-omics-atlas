#!/usr/bin/env python
"""Revision R1, Fig. 2 (pilot, D40): plot data, read from the CHECKED result files only (no statistic computed here
except the per-gene mean of four standardized changes for panel d). Spec: FIGURE_LEGENDS_draft3.md.
Outputs 05_figures/data/fig2{a,b,c,d,e}.tsv and fig2_facts.json (counts the renderer prints or asserts)."""
import json, re, numpy as np, pandas as pd
from pathlib import Path
R1 = Path(__file__).resolve().parents[1]; A = R1 / "04_analysis"; O = R1 / "05_figures" / "data"
NAME = {"gse141221_adipose": "DiOGenes", "gse77962_adipose": "Vink et al.", "gse43471_adipose": "Campbell et al.", "gse84046_adipose": "Van Bussel et al."}
ORD = list(NAME)
p = pd.read_csv(A / "p12_v2.tsv", sep="\t"); p = p[p.discovery.isin(ORD) & p.replication.isin(ORD)].copy(); assert len(p) == 12
p["first"] = p.discovery.map(NAME); p["second"] = p.replication.map(NAME)
p[["first", "second", "n_disc", "n_rep", "k_disc_fdr05", "same_sign", "same_sign_lo", "same_sign_hi", "chance", "same_sign_ceiling"]].to_csv(O / "fig2a.tsv", sep="\t", index=False)
b = p[p.discovery.map(ORD.index) < p.replication.map(ORD.index)].copy(); assert len(b) == 6
rev = p.set_index(["replication", "discovery"]).rho_ceiling
b["ref_other"] = [rev[(d, r)] for d, r in zip(b.discovery, b.replication)]
b["ref_lo"] = b[["rho_ceiling", "ref_other"]].min(axis=1); b["ref_hi"] = b[["rho_ceiling", "ref_other"]].max(axis=1)
b["ref"] = b["rho_ceiling"]  # one reference per pair: the pair as ordered (author, D45)
b[["first", "second", "rho", "rho_lo", "rho_hi", "ref", "ref_lo", "ref_hi", "n_genes"]].to_csv(O / "fig2b.tsv", sep="\t", index=False)
assert (b.n_genes == 11475).all()
c = pd.read_csv(A / "p13_core_genes.tsv", sep="\t"); assert len(c) == 584
fa = [set(l.rstrip("\n").split("\t")[2:]) for l in open(A / "gene_sets" / "Reactome_Pathways_2024.gmt", encoding="utf-8") if l.startswith("Fatty Acid Metabolism\t")][0]
c["fatty_acid"] = c.gene.isin(fa)
c["ribosomal"] = c.gene.str.match(r"^(RP[LS]\d+[A-Z]?\d*|RPLP[012]|RPSA)$") & (c.direction == "up") & (c.gene != "RPL36AL")
dcols = {f"d_{k.split('_')[0]}": v for k, v in NAME.items()}
c["mean_d"] = c[list(dcols)].mean(axis=1)
c = c.sort_values(["direction", "mean_d"], ascending=[False, False]).reset_index(drop=True); c["row"] = np.arange(len(c))
c.rename(columns=dcols)[["row", "gene", "direction", "fatty_acid", "ribosomal", "mean_d"] + list(dcols.values())].to_csv(O / "fig2c.tsv", sep="\t", index=False)
g = pd.read_csv(A / "metsim_bmi_reference.tsv", sep="\t")[["gene", "bmi_beta", "bmi_p"]].dropna().query("gene != '---'").drop_duplicates("gene").set_index("gene")
from statsmodels.stats.multitest import multipletests
g = g[multipletests(g.bmi_p, method="fdr_bh")[1] < 0.05]
d = c[c.gene.isin(g.index)].copy(); d["bmi_beta"] = g.bmi_beta.reindex(d.gene).to_numpy()
d["opposite"] = np.sign(np.where(d.direction == "up", 1, -1)) != np.sign(d.bmi_beta)
d[["gene", "direction", "mean_d", "bmi_beta", "opposite", "fatty_acid"]].to_csv(O / "fig2d.tsv", sep="\t", index=False)
e = c[c.fatty_acid & (c.direction == "down")].rename(columns=dcols); assert len(e) == 25
e = e[["gene"] + list(dcols.values()) + ["d_bypass_2y", "q_bypass_2y"]].rename(columns={"d_bypass_2y": "Gastric bypass, 2 years"}).sort_values("DiOGenes")
e.to_csv(O / "fig2e.tsv", sep="\t", index=False)
facts = {"core": len(c), "up": int((c.direction == "up").sum()), "down": int((c.direction == "down").sum()), "fatty_acid_core": int(c.fatty_acid.sum()),
         "ribosomal": int(c.ribosomal.sum()), "d_n": len(d), "d_opposite": int(d.opposite.sum()), "e_bypass_missing": int(e["Gastric bypass, 2 years"].isna().sum())}
# numbers-vs-sheet: the counts printed in the figure must equal the sheet rows
s = pd.read_csv(R1 / "03_ledger" / "NUMBERS.tsv", sep="\t").set_index("key").value
assert s["p15.adipose core genes, direction during the diet"].startswith(f"{facts['d_opposite']} of {facts['d_n']} "), facts
assert s["p13.core_ribosomal_protein_genes"].startswith(f"{facts['ribosomal']} of {facts['up']}"), facts
json.dump(facts, open(O / "fig2_facts.json", "w"), indent=1); print(facts)
