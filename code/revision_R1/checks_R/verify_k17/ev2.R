rd <- function(p) read.delim(p, sep="\t", quote="", check.names=FALSE, colClasses="character", na.strings=character(0), fileEncoding="UTF-8")
e <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
sh <- function(p, f) { x <- e[e$panel %in% p & e$field %in% f,]; for (i in seq_len(nrow(x))) cat("\n##", x$panel[i], "|", x$field[i], "| scope:", x$scope[i], "|", x$verdict[i], "\n  V:", substr(x$value_extracted[i],1,900), "\n  C:", x$corrected_value[i], "\n  Q:", substr(x$evidence_quote[i],1,400), "\n") }
sh(c("nowak_metformin_proteome","bagheri","mtbls218","gse141221_adipose_table"), c("n_analysed","arms_and_analysed","arms_and_arms_analysed","arms_analysed","country_setting","race_ethnicity","publication"))
sh(c("bbs_metabolon","liver_table","reversal_olink_bbs"), c("sampling_phase","time_to_post","time_to_post_sample","time_baseline_to_post"))
sh(c("gse141221_adipose_table"), c("weight_change","weight_change_at_post","weight_by_visit"))
sh(c("gse157585_muscle_table","gse43471_adipose_table","step_semaglutide_proteome","gse273902_blood_table","gse161643_muscle_bariatric_table","gse171140_muscle_exercise","gse117070_muscle_exercise_table"), c("n_analysed","arms_and_analysed","arms_analysed","arms_and_arms_analysed"))
