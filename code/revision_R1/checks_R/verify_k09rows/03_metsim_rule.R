suppressMessages(library(data.table)); z <- readRDS("verify_k09rows/metsim.rds"); pr <- z$pr; m <- z$m; int <- z$int; old <- z$old; new <- z$new; sh <- z$sh
drop <- setdiff(int$gene, old$gene); cat("intermediate genes dropped from old table:", length(drop), "\n"); print(head(sort(drop), 60)); print(table(substr(drop, 1, 3))[order(-table(substr(drop, 1, 3)))][1:15])
cat("p of dropped: "); print(summary(int[gene %in% drop]$bmi_p)); cat("kept: "); print(summary(int[!gene %in% drop]$bmi_p))
# match intermediate betas to probes
key <- function(x) sprintf("%.10e", x); pk <- pr[, .(probe, beta, p, k = key(beta))]
im <- merge(int[, .(gene, bmi_beta, bmi_p, k = key(bmi_beta))], pk, by = "k", all.x = TRUE)
cat("intermediate genes whose beta equals some probe's beta:", uniqueN(im[!is.na(probe)]$gene), "of", nrow(int), "; p also equal:", sum(abs(im$bmi_p - im$p) <= 1e-8 * im$bmi_p, na.rm = TRUE), "\n")
im <- merge(im, m, by = "probe", all.x = TRUE, suffixes = c("", ".map"))
cat("mapping file symbol of the matched probe vs intermediate gene: equal", sum(im$gene == im$gene.map, na.rm = TRUE), " equal after toupper", sum(im$gene == toupper(im$gene.map), na.rm = TRUE), " multi-symbol probe", sum(grepl("///", im$gene.map)), " probe not in map", sum(is.na(im$gene.map)), "\n")
print(head(im[gene != toupper(gene.map) | is.na(gene.map)], 25))
fwrite(im, "verify_k09rows/out_metsim_intermediate_probe_match.tsv", sep = "\t")
# the 632 shared genes that differ: which probe did old use, and is it a smaller or larger p than the min-p probe?
d <- sh[abs(bmi_beta - beta) >= 1e-9]; dm <- merge(d[, .(gene, old_beta = bmi_beta, old_p = bmi_p, new_probe = probe, new_beta = beta, new_p = p)], im[, .(gene, old_probe = probe, old_map = gene.map)], by = "gene", all.x = TRUE)
cat("differing shared genes:", nrow(d), "; old probe identified:", sum(!is.na(dm$old_probe)), "; old p > rebuilt p:", sum(dm$old_p > dm$new_p), "; old p < rebuilt p:", sum(dm$old_p < dm$new_p), "\n")
cat("old probe's map entry is multi-symbol:", sum(grepl("///", dm$old_map)), "; single:", sum(!grepl("///", dm$old_map) & !is.na(dm$old_map)), "\n")
cat("new probe suffix types: "); print(table(sub("^[0-9]+", "", dm$new_probe))); cat("old probe suffix types: "); print(table(sub("^[0-9]+", "", dm$old_probe)))
print(head(dm[order(new_p)], 15))
cat("sign flips among differing:", sum(sign(dm$old_beta) != sign(dm$new_beta)), "\n")
