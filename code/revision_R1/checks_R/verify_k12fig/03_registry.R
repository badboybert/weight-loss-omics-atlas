suppressMessages(library(data.table)); options(width = 250)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; D <- file.path(R1, "05_figures/data")
X <- readRDS("S.rds"); S <- X$S; f <- fread(file.path(D, "fig2b.tsv")); f3 <- fread(file.path(D, "fig3c.tsv"))
cat("Campbell rho diffs: dio-camp", cor(S$dio$d, S$camp$d, method = "spearman") - f$rho[2], " camp-vb", cor(S$camp$d, S$vb$d, method = "spearman") - f$rho[4], " vink-camp", cor(S$vink$d, S$camp$d, method = "spearman") - f$rho[6], " camp-kerr", cor(S$camp$d, S$kerr$d, method = "spearman") - f3$rho[6], "\n")
r <- fread(file.path(R1, "03_ledger/REGISTRY.tsv")); cat("registry rows", nrow(r), " distinct panel", uniqueN(r$panel), "\n")
print(r[, .N, by = set]); print(r[, .N, by = .(layer, tissue)][order(layer, tissue)])
# my own family call from the intervention text, by hand rules written independently
r[, pk := ifelse(panel == "yousri_rygb_12yr", "yousri_rygb_2yr", panel)]
tg <- function(t) ifelse(t == "subcutaneous adipose", "Adipose tissue", ifelse(t == "liver", "Liver", ifelse(t == "skeletal muscle", "Skeletal muscle", ifelse(t %in% c("plasma", "serum"), "Plasma or serum", "Blood cells"))))
r[, tissue_group := tg(tissue)]; r[, lay := ifelse(layer == "methylation", "Methylome", paste0(toupper(substr(layer, 1, 1)), substr(layer, 2, 99)))]
cat("comparisons by row:\n"); print(r[, .(comparisons = .N, panels = uniqueN(pk)), by = .(tissue_group, lay)][order(-comparisons)])
pan <- r[!duplicated(pk)]; cat("panels:", nrow(pan), "\n"); print(pan[, .N, by = .(s = sub(" .*", "", set))]); print(pan[, .N, by = set])
print(r[, .(panel, tissue, intervention, set, comparison)])
a <- fread(file.path(D, "fig1a.tsv")); cat("fig1a sum", sum(a$panels), "\n"); print(a[, .(n = sum(panels)), by = .(tissue_group, layer)][order(-n)]); print(a[, .(n = sum(panels)), by = set3])
mine <- pan[, .(panels = .N), by = .(layer = lay, tissue_group, set3 = ifelse(grepl("^primary", set), "Primary", ifelse(set == "secondary", "Secondary", "Atlas only")))]
chk <- merge(a[, .(n = sum(panels)), by = .(layer, tissue_group, set3)], mine, by = c("layer", "tissue_group", "set3"), all = TRUE); cat("fig1a vs registry by layer/tissue/set mismatches:", sum(is.na(chk$n) | is.na(chk$panels) | chk$n != chk$panels), "\n")
b <- fread(file.path(D, "fig7a.tsv")); m7 <- r[, .(c2 = .N), by = .(layer = lay, tissue_group)]; ch7 <- merge(b[, .(n = sum(comparisons)), by = .(layer, tissue_group)], m7, all = TRUE, by = c("layer", "tissue_group")); cat("fig7a vs registry mismatches:", sum(ch7$n != ch7$c2 | is.na(ch7$n) | is.na(ch7$c2)), " total", sum(b$comparisons), "\n")
cat("source studies / distinct GSE etc: panels", uniqueN(r$pk), "\n")
