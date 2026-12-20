suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
out <- file.path(R1, "04_analysis/verify_k12")
rd <- function(p) fread(file.path(R1, p), sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8")
e <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
m <- rd("03_ledger/MEMBERSHIP_44_panels.tsv"); m[, key := sub(" .*", "", panel)]
r <- rd("03_ledger/REGISTRY.tsv"); r[, key := sub(" .*", "", panel)]
d <- rd("02_drafts_in/2026-12-10_C18_K11-applied-additional-file/ADDITIONAL_FILE_all_panels_draft1.tsv")
d[, key := sub(" .*", "", `Atlas ID`)]
d[Panel == "Haas et al.", key := "gse106737_liver_bariatric_table"]
d[Panel == "Clarke et al.", key := "gse117070_muscle_exercise_table"]
d[Panel == "Narath et al.", key := "mtbls218"]
stopifnot(all(d$key %in% m$key), !anyDuplicated(d$key), setequal(d$key, m$key))
# --- Q4 / Q2 mechanical checks
x <- merge(d[, .(row = .I, Panel, key, set_draft = `Analysis set`, n_draft = `n analyzed`, id_draft = `Identity check`, atlas = `Atlas ID`, tissue_d = Tissue, layer_d = `Omic layer`)],
           m[, .(key, mpanel = panel, set_m = set, n_m = n_analysed, layer_m = layer, tissue_m = tissue)], by = "key")
rr <- r[, .(n_reg = paste(unique(n), collapse = "/"), n_reg_first = n[1], ids = identity_screened[1], set_r = set[1], cmp = paste(comparison, n, sep = ":", collapse = "; ")), by = key]
x <- merge(x, rr, by = "key", all.x = TRUE)[order(row)]
fwrite(x, file.path(out, "q2_q4_n_set_check.tsv"), sep = "\t")
options(width = 250)
print(x[, .(row, Panel, set_draft, set_m, n_draft, n_m, n_reg, id_draft, ids, atlas_ok = (atlas == mpanel) | (atlas == "not in the atlas" & is.na(n_reg)))])
print(x[, .(row, tissue_d, tissue_m, layer_d, layer_m)])
cat("set counts draft:\n"); print(table(d$`Analysis set`)); cat("membership:\n"); print(table(m$set))
keep <- c("accession","publication","design","intervention","intervention_delivered","intervention_as_delivered","arms_and_analysed","arms_and_arms_analysed","arms_analysed",
          "n_analysed","sex","age","baseline_bmi","baseline_glycaemia","glycaemia","time_to_post","time_to_post_sample","time_baseline_to_post","weight_change","weight_change_at_post",
          "sampling_phase","platform","medication","attrition","shares_participants_with","shared_participants","tissue","controls_28_women","weight_by_visit","weight_loss_by_arm","weight_stable_period","participants_source","regain_and_late_minus_early_tables")
longq <- c("n_analysed","sex","age","baseline_bmi","baseline_glycaemia","glycaemia","weight_change","weight_change_at_post","attrition","medication","time_to_post","time_to_post_sample","time_baseline_to_post")
sink(file.path(out, "evidence_compact.txt"))
for (i in seq_len(nrow(d))) {
  k <- d$key[i]; g <- e[panel == k & field %in% keep]
  cat("\n=================== ROW ", i, " ", d$Panel[i], " | ", k, "\n", sep = "")
  for (j in seq_len(nrow(g))) with(g[j], cat("* ", field, " [", verdict, "] scope={", scope, "}\n    V: ", value_extracted,
    if (nzchar(corrected_value)) paste0("\n    CORRECTED: ", corrected_value) else "",
    if (field %in% longq) paste0("\n    Q: ", substr(evidence_quote, 1, 450)) else "", "\n", sep = ""))
}
sink()
