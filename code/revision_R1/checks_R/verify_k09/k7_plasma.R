suppressMessages({library(data.table); library(readxl)})
pp <- fread("04_analysis/p9_pairs.tsv"); pn <- fread("04_analysis/p9_panels.tsv"); print(pn)
bar <- c("bbs", "yousri_2y", "yousri_12y"); tr <- c("direct", "step1")
x <- pp[(discovery %in% bar & replication %in% tr) | (discovery %in% tr & replication %in% bar)]
print(x[, .(discovery, replication, shared_proteins, rho = round(rho, 3), k = k_discovery_fdr05, same = round(same_sign, 3), chance = round(chance_same_sign, 3))])
cat("range incl 12y:", round(range(x$same_sign), 3), " excl 12y:", round(range(x[discovery != "yousri_12y" & replication != "yousri_12y"]$same_sign), 3), " chance range excl 12y:", round(range(x[discovery != "yousri_12y" & replication != "yousri_12y"]$chance_same_sign), 3), "\n")
print(pp[discovery %in% tr & replication %in% tr, .(discovery, replication, round(same_sign, 3), round(rho, 3))])
print(pp[discovery == "bbs" & replication == "yousri_2y"])
f <- "../../data/proteome/goudswaard2023_supp.xlsx"; sh <- excel_sheets(f); print(sh)
for (s in sh[grepl("5", sh)]) { y <- suppressMessages(read_excel(f, sheet = s, col_names = FALSE, n_max = 6)); cat("==", s, "\n"); print(as.data.frame(y)[, 1:min(12, ncol(y))]) }
ax <- fread("../results/bmi_axis_proteome.tsv"); cat("axis rows", nrow(ax), " p<.05:", sum(ax$bmi_p < .05), " share positive among p<.05:", round(mean(ax[bmi_p < .05]$bmi_beta > 0), 3), "\n")
# recompute P15 for DiRECT and STEP1 from the raw effect tables
one <- function(file) { t <- fread(file); t[, z := rev_beta / rev_se]; t <- t[!is.na(UniProt) & !is.na(z) & !is.na(rev_p)]
  t <- t[, .(UniProt = unlist(strsplit(UniProt, "[|;, ]+"))), by = .(id = seq_len(nrow(t)), z, p = rev_p)]; t <- t[grepl("^[A-Z][A-Z0-9]{5,9}$", UniProt)]
  t <- t[order(p)][!duplicated(UniProt)]; t[, q := p.adjust(p, "BH")]; t }
a <- ax[bmi_p < .05]
for (nm in c("reversal_somascan_direct", "step_semaglutide_proteome_reversal", "reversal_olink_bbs")) { t <- one(paste0("../../data/proteome/", nm, ".tsv")); s <- merge(t[q < .05], a, by = "UniProt"); opp <- sign(s$z) != sign(s$bmi_beta)
  pa <- mean(s$z > 0); pb <- mean(a$bmi_beta > 0); cat(nm, "proteins", nrow(t), "changed", sum(t$q < .05), "with ref", nrow(s), "opp", sum(opp), round(mean(opp), 3), " chance", round(pa*(1-pb)+(1-pa)*pb, 3), "\n") }
s <- fread("04_analysis/p13b_summary.tsv"); s[, `:=`(core_pct = 100*core_fdr05/core_measured, non_pct = 100*noncore_fdr05/noncore_measured)]; print(s[layer == "protein", .(panel, core_pct = round(core_pct, 1), non_pct = round(non_pct, 1), diff = round(core_pct - non_pct, 1), fisher = signif(fisher_p_core_vs_noncore_fdr05, 2))])
for (i in 1:5) cat(s$panel[i], " fisher recomputed:", signif(fisher.test(matrix(c(s$core_fdr05[i], s$core_measured[i]-s$core_fdr05[i], s$noncore_fdr05[i], s$noncore_measured[i]-s$noncore_fdr05[i]), 2))$p.value, 2), "\n")
