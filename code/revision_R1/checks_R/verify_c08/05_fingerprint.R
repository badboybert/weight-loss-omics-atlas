# task 4: do the fingerprints stored with the result files match the CURRENT panel + pair files? (md5 over name + bytes, sorted keys)
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08")
fp <- function(keys) { keys <- unique(keys); keys <- keys[order(keys[, 1], keys[, 2]), , drop = FALSE]; tmp <- file.path(V, "_fp.tmp"); con <- file(tmp, "wb")
  for (i in seq_len(nrow(keys))) for (f in c(file.path(A04, "panels", paste0(keys[i, 1], ".expr.parquet")), file.path(A04, "effects", paste0(keys[i, 1], "__", keys[i, 2], ".pairs.tsv")))) { writeBin(charToRaw(basename(f)), con); writeBin(readBin(f, "raw", file.info(f)$size), con) }
  close(con); h <- unname(tools::md5sum(tmp)); unlink(tmp); h }
P <- c("gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose")
m12 <- jsonlite::fromJSON(file.path(A04, "p12_v2.meta.json")); h <- fp(cbind(P, "baseline_to_end")); cat("p12_v2.meta.json fingerprint", m12$fingerprint, " current inputs", h, " match:", h == m12$fingerprint, "\n")
bt <- rbind(c("gse141221_adipose", "baseline_to_end_all3"), c("gse141221_adipose", "baseline_to_stable"), c("gse77962_adipose", "baseline_to_end_all3"), c("gse77962_adipose", "baseline_to_stable"), c("gse84046_adipose", "baseline_to_end"), c("gse43471_adipose", "baseline_to_end"),
            c("gse199063_adipose", "baseline_to_end"), c("gse199063_adipose", "baseline_to_year5"), c("gse141221_adipose", "end_to_stable"), c("gse77962_adipose", "end_to_stable"))
m7 <- jsonlite::fromJSON(file.path(A04, "p7.meta.json")); h <- fp(bt); cat("p7.meta.json fingerprint", m7$fingerprint, " current inputs", h, " match:", h == m7$fingerprint, "\n")
fi <- function(p) { x <- file.info(Sys.glob(file.path(A04, p))); data.frame(file = sub(paste0(A04, "/"), "", rownames(x), fixed = TRUE), mtime = format(x$mtime, "%m-%d %H:%M:%S")) }
print(rbind(fi("panels/*.parquet"), fi("effects/*.pairs.tsv"), fi("p12*"), fi("p7*"), fi("p16*"), fi("panels_built.tsv"), fi("build_panels.py"), fi("replib.py"), fi("../03_ledger/NUMBERS.tsv"), fi("../03_ledger/DECISIONS.md")), row.names = FALSE)
