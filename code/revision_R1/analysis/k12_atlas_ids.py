#!/usr/bin/env python
"""Revision R1, K12: proposed clean atlas IDs (cohort_tissue_layer) for the 41 registry panel names. Proposal only:
the registry, the atlas files and the drafts keep the legacy names until the author approves (applied at the atlas build)."""
import pandas as pd
from pathlib import Path
R1 = Path(__file__).resolve().parents[1]
NEW = {"gse141221_adipose_table": "diogenes_adipose_rna", "gse77962_adipose_diet_table": "vink_adipose_rna", "gse43471_adipose_table": "campbell_adipose_rna",
       "adipose_table (GSE84046)": "vanbussel_adipose_rna", "gse199063_adipose_table": "kerr_adipose_rna", "liver_table (GSE83452)": "lefebvre_liver_rna",
       "directplus": "directplus_blood_dnam", "central_emtab8956": "central_blood_dnam", "drift2": "drift2_blood_dnam", "reversal_olink_bbs": "bybandsleeve_serum_prot",
       "yousri_rygb_2yr": "yousri_plasma_prot_2y", "yousri_rygb_12yr": "yousri_plasma_prot_12y", "reversal_somascan_direct": "direct_plasma_prot",
       "step_semaglutide_proteome": "step1_serum_prot", "bbs_metabolon": "bybandsleeve_serum_metab", "palau": "palau_serum_metab",
       "gse70529_adipose_dose_table": "magkos_adipose_rna", "gse107894_adipose_metformin_table": "kulkarni2018_adipose_rna", "gse224310_adipose_exercise_table": "dreher_adipose_rna",
       "benton_sat": "benton_adipose_dnam", "gse48452_liver_table": "ahrens_liver_rna", "gse157585_muscle_table": "kulkarni2020_muscle_rna",
       "gse83352_muscle_exercise_table": "barberio2016_muscle_rna", "gse161643_muscle_bariatric_table": "barberio2021_muscle_rna", "gse60655_muscle_expression_table": "lindholm_muscle_rna",
       "gse60655_muscle_exercise": "lindholm_muscle_dnam", "gse171140_muscle_exercise": "landen_muscle_dnam", "gse114763_muscle_detraining": "seaborne_muscle_dnam",
       "gse273902_blood_table": "roux_blood_rna", "gse28358_pbmc_diet_table": "castaner_pbmc_rna", "gse193771_blood_exercise_table": "altmae_blood_rna",
       "gse310742_blood_glp1ra_table": "sanchezlopez_neutrophil_rna", "gse193730_blood_exercise": "plazaflorido_blood_dnam", "leipzig": "mueller_blood_dnam", "predimed": "arpon_blood_dnam",
       "reversal_emperor": "emperor_plasma_prot", "nowak_metformin_proteome": "connolly_plasma_prot", "bariatric_ms_proteome": "weweralbrechtsen_plasma_prot",
       "bagheri": "bagheri_plasma_metab", "liraglutide_proteome": "masood_plasma_prot", "dapagliflozin_proteome": "liu_serum_prot"}
r = pd.read_csv(R1 / "03_ledger" / "REGISTRY.tsv", sep="\t"); names = list(dict.fromkeys(r.panel))
assert set(names) == set(NEW) and len(set(NEW.values())) == len(NEW) == 41
LAY = {"rna": "transcriptome", "dnam": "methylation", "prot": "proteome", "metab": "metabolome"}; g = r.drop_duplicates("panel").set_index("panel")
for old, new in NEW.items():  # the layer code must agree with the registry
    assert LAY[new.split("_")[2]] == g.layer[old], (old, new)
a = pd.read_csv(R1 / "02_drafts_in/2026-12-10_C18_K11-applied-additional-file/ADDITIONAL_FILE_all_panels_draft1.tsv", sep="\t", dtype=str)
lab = dict(zip(a["Atlas ID"], a["Panel"])); assert set(NEW) <= set(lab), set(NEW) - set(lab)
out = pd.DataFrame({"panel_label": [lab[o] for o in names], "current_atlas_id": names, "proposed_atlas_id": [NEW[o] for o in names], "tissue": g.tissue[names].values, "layer": g.layer[names].values})
out.to_csv(R1 / "01_tables_out/2026-12-10_K12_reply-to-C18/ATLAS_ID_proposal.tsv", sep="\t", index=False); print(out.to_string())
