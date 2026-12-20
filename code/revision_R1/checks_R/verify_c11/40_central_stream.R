# verify_c11: CENTRAL rule f. Stream the beta matrix (all rows); per-CpG stats of T18 - T0 at 120 and at 96.
# The removed set is derived here: match list (pass4_T2_matches.json) x analysed DIRECT-PLUS arms taken from the SDRF
# (MED / greenMED, individual 282 out), NOT from panels_meth/. Compared afterwards with the file lists.
suppressMessages(library(data.table))
M   <- "<PROJECT>/data/methylation"
R1  <- "<PROJECT>/signature-pivot/revision_R1"
A04 <- file.path(R1, "04_analysis"); V <- file.path(A04, "verify_c11")
rd <- function(p) { x <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character"); stopifnot(nrow(x) > 0); x }
s <- rd(file.path(M, "directplus_e12527/E-MTAB-12527.sdrf.txt")); s <- s[grepl("_Grn$", s[["Assay Name"]]), ]
s$ind <- s[["Characteristics[individual]"]]; s$time <- s[["Factor Value[time]"]]; s$diet <- s[["Factor Value[diet]"]]
ids <- intersect(s$ind[s$time == "0"], s$ind[s$time == "18"]); arm <- s$diet[match(ids, s$ind)]
dp_an <- ids[arm %in% c("MED", "greenMED") & ids != "282"]; cat("DIRECT-PLUS analysed individuals from SDRF:", length(dp_an), "\n")
dpf <- rd(file.path(A04, "panels_meth/directplus.pairs.tsv")); cat("directplus.pairs.tsv n:", nrow(dpf), " same set as SDRF-derived:", setequal(dpf$participant, dp_an), "\n"); print(table(dpf$arm))
m <- jsonlite::fromJSON(file.path(R1, "03_ledger/cohort_table_work/pass4_T2_matches.json")); m$directplus_individual <- as.character(m$directplus_individual); m$central_individual <- as.character(m$central_individual)
cat("match list rows:", nrow(m), " unique central:", length(unique(m$central_individual)), " unique dp:", length(unique(m$directplus_individual)), "\n")
mine <- rd(file.path(A04, "verify_step2/central_directplus_matches_mine.tsv"))
cat("earlier independent list rows:", nrow(mine), " same (ce,dp) pairs as json:", setequal(paste(mine$ce, mine$dp), paste(m$central_individual, m$directplus_individual)), "\n")
m$dp_arm_sdrf <- s$diet[match(m$directplus_individual, s$ind)]; m$dp_paired <- m$directplus_individual %in% ids; m$in_dp_an <- m$directplus_individual %in% dp_an
cat("json arm == SDRF arm for all:", all(m$directplus_arm == m$dp_arm_sdrf), "\n"); print(table(arm_sdrf = m$dp_arm_sdrf, analysed = m$in_dp_an, paired = m$dp_paired))
out <- sort(m$central_individual[m$in_dp_an]); cat("removed (", length(out), "):", out, "\n")
write.table(m[, c("central_individual", "directplus_individual", "directplus_arm", "dp_arm_sdrf", "dp_paired", "in_dp_an", "age_gap", "sex_dp", "sex_ce")], file.path(V, "central_matches_checked.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
f <- file.path(M, "central_e8956/central_blood_betas.tsv.gz"); con <- gzfile(f, "r"); H <- gsub('"', "", strsplit(readLines(con, n = 1), "\t", fixed = TRUE)[[1]])
h <- H[-1]; id <- sub("_CENTRAL.*", "", h); tm <- sub(".*_T", "", h); pid <- intersect(id[tm == "0"], id[tm == "18"]); pid <- pid[order(as.numeric(pid))]
stopifnot(all(out %in% pid)); keep <- !pid %in% out; cat("CENTRAL pairs:", length(pid), " kept:", sum(keep), "\n")
prf <- rd(file.path(A04, "panels_meth/central_rule_f.pairs.tsv")); cat("central_rule_f.pairs.tsv n:", nrow(prf), " same set as mine:", setequal(prf$participant, pid[keep]), " in_directplus column TRUE count in kept file:", sum(prf$in_directplus == "True"), "\n")
pra <- rd(file.path(A04, "panels_meth/central.pairs.tsv")); cat("central.pairs.tsv in_directplus True:", sum(pra$in_directplus == "True"), " ; of those removed:", sum(pra$participant[pra$in_directplus == "True"] %in% out), " ; same set as the 40 of the json:", setequal(pra$participant[pra$in_directplus == "True"], m$central_individual), "\n")
pre <- paste0(pid, "_CENTRAL_T0"); post <- paste0(pid, "_CENTRAL_T18"); acc <- list(); t0 <- Sys.time(); nr <- 0
st <- function(D) { n <- rowSums(!is.na(D)); mu <- rowMeans(D, na.rm = TRUE); sd <- sqrt(rowSums((D - mu)^2, na.rm = TRUE) / pmax(n - 1, 1)); list(n = n, mu = mu, sd = sd) }
repeat { x <- readLines(con, n = 20000); if (!length(x)) break
  dt <- fread(text = x, header = FALSE, sep = "\t", na.strings = c("", "NA", "NaN"), quote = "", showProgress = FALSE); stopifnot(ncol(dt) == length(H))
  X <- as.matrix(dt[, -1]); storage.mode(X) <- "double"; colnames(X) <- h; D <- X[, post] - X[, pre]; a <- st(D); b <- st(D[, keep]); nr <- nr + nrow(D)
  acc[[length(acc) + 1]] <- data.frame(cpg = gsub('"', "", dt[[1]]), n120 = a$n, mu120 = a$mu, sd120 = a$sd, n96 = b$n, mu96 = b$mu, sd96 = b$sd, stringsAsFactors = FALSE)
  cat(sprintf("rows %d  %.1f min\n", nr, as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console() }
close(con); S <- do.call(rbind, acc); stopifnot(!any(duplicated(S$cpg))); saveRDS(list(S = S, out = out, pid = pid), file.path(V, "central_c11.rds")); cat("DONE rows", nrow(S), "\n")
