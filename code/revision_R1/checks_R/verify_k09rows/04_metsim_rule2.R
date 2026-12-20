suppressMessages(library(data.table)); z <- readRDS("verify_k09rows/metsim.rds"); pr <- z$pr; m <- z$m; int <- z$int; old <- z$old; new <- z$new
im <- fread("verify_k09rows/out_metsim_intermediate_probe_match.tsv")
drop <- setdiff(int$gene, old$gene); cat("dropped: with '///'", sum(grepl("///", drop)), " without:", sum(!grepl("///", drop)), "\n"); print(drop[!grepl("///", drop)])
m[, mi := .I]; pr[, ri := .I]   # mi: row in mapping file; ri: row in series matrix
im <- merge(im, m[, .(probe, mi)], by = "probe", all.x = TRUE); im <- merge(im, pr[, .(probe, ri)], by = "probe", all.x = TRUE)
cat("rows of mapping file used by the intermediate table: max", max(im$mi, na.rm = TRUE), "of", nrow(m), "; series-matrix row max", max(im$ri, na.rm = TRUE), "of", nrow(pr), "\n")
cat("probes in series matrix not in mapping:", sum(!pr$probe %in% m$probe), " mapping probes not in matrix:", sum(!m$probe %in% pr$probe), "\n")
cat("is series matrix probe order == mapping order (for shared)?", identical(pr$probe[pr$probe %in% m$probe], m$probe[m$probe %in% pr$probe]), "\n")
# candidate: min-p among the first K rows of the mapping, symbols uppercased, '///' kept as its own label
K <- max(im$mi, na.rm = TRUE)
for (k in c(K, nrow(m))) { t <- merge(pr, m[mi <= k], by = "probe"); t[, gene := toupper(gene)]; t <- t[order(p)][!duplicated(gene)]; x <- merge(int, t, by = "gene")
  cat(sprintf("rule: uppercase label (multi-symbol kept as label), min p over mapping rows 1..%d: genes %d, intermediate %d, shared %d, identical beta %d\n", k, nrow(t), nrow(int), nrow(x), sum(abs(x$bmi_beta - x$beta) < 1e-9))) }
# where do the rebuilt table's winning probes sit for the 632 differing genes, and for genes only in rebuilt?
sh <- z$sh; d <- sh[abs(bmi_beta - beta) >= 1e-9]; d <- merge(d, m[, .(probe, mi)], by = "probe")
cat("differing genes: rebuilt probe's mapping row: min", min(d$mi), " share > K:", mean(d$mi > K), "\n")
on <- new[!gene %in% old$gene]; on <- merge(on, m[, .(probe, mi)], by = "probe")
cat("genes only in rebuilt:", nrow(on), "; lowercase in symbol:", sum(grepl("[a-z]", on$gene)), "; uppercase version present in old:", sum(toupper(on$gene) %in% old$gene), "; all probes of gene beyond row K:", sum(on$mi > K), "\n")
allp <- merge(m[!grepl("///", gene)], pr, by = "probe"); firstrow <- allp[, .(minmi = min(mi)), by = gene]
on <- merge(on, firstrow, by = "gene"); cat("  only-in-rebuilt genes: every probe beyond row K:", sum(on$minmi > K), "; lowercase and not:", sum(grepl("[a-z]", on$gene) & on$minmi <= K), "; neither:", sum(!grepl("[a-z]", on$gene) & on$minmi <= K), "\n")
oo <- old[!gene %in% new$gene]; cat("genes only in old:", nrow(oo), "; equal toupper(rebuilt symbol):", sum(oo$gene %in% toupper(new$gene)), "; other:", sum(!oo$gene %in% toupper(new$gene)), head(oo$gene[!oo$gene %in% toupper(new$gene)]), "\n")
# case-insensitive comparison
new[, G := toupper(gene)]; cat("rebuilt symbols colliding after toupper:", sum(duplicated(new$G)), "\n"); cs <- merge(old, new, by.x = "gene", by.y = "G")
cat("case-insensitive: shared", nrow(cs), " only old", nrow(old) - nrow(cs), " only rebuilt", nrow(new) - nrow(cs), " identical", sum(abs(cs$bmi_beta - cs$beta) < 1e-9), " same sign", mean(sign(cs$bmi_beta) == sign(cs$beta)), "\n")
cat("K =", K, " probe at K:", m$probe[K], " next:", m$probe[K + 1], "\n"); print(table(beyondK = m$mi > K, type = sub("^[0-9]+", "", m$probe))[, 1:8])
