# DRIFT2: are the 59 rs rows usable genotypes? and identity of repeated arrays from them
OUT <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_step2"
x <- readRDS(file.path(OUT, "meth_drift2.rds")); G <- x$G; rs <- G[grepl("^rs", rownames(G)), ]; cat("rs rows", nrow(rs), " NA share", mean(is.na(rs)), "\n")
print(round(rs[1:5, 1:8], 3)); cat("share of rs values <0.2 / 0.3-0.7 / >0.8:", round(c(mean(rs < .2, na.rm = TRUE), mean(rs > .3 & rs < .7, na.rm = TRUE), mean(rs > .8, na.rm = TRUE)), 3), "\n")
call <- ifelse(rs < .2, 0, ifelse(rs > .8, 2, ifelse(rs > .3 & rs < .7, 1, NA))); cat("call rate", mean(!is.na(call)), "\n")
n <- ncol(call); Dm <- matrix(NA, n, n, dimnames = list(colnames(call), colnames(call))); for (i in 1:n) for (j in 1:n) { ok <- !is.na(call[, i]) & !is.na(call[, j]); Dm[i, j] <- sum(call[ok, i] != call[ok, j]) }
sid <- sub("(BL|T3M).*", "", colnames(call)); same <- outer(sid, sid, "=="); ut <- upper.tri(Dm)
cat("discordant rs calls: same-subject array pairs (n =", sum(same & ut), "): max", max(Dm[same & ut]), " ; different-subject pairs (n =", sum(!same & ut), "): min", min(Dm[!same & ut]), " median", median(Dm[!same & ut]), "\n")
for (cn in grep("#", colnames(call), value = TRUE)) { tw <- sub("#.*", "", cn); o <- Dm[cn, ]; o[sid == sub("(BL|T3M).*", "", tw)] <- NA; cat(sprintf("  %s: copy1 vs copy2 %d discordant ; copy2 vs nearest other subject %d\n", tw, Dm[cn, tw], min(o, na.rm = TRUE))) }
# array-level similarity of the copies on the non-rs genotype-like probes and overall: how different are technical copies vs visits?
P <- x$pairs_all; cat("pairs with replicate arrays:\n"); print(P[grepl(";", P$pre) | grepl(";", P$post), c("participant", "pre", "post")], row.names = FALSE)
