suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"
V <- file.path(R1, "04_analysis/verify_atlas2"); D <- file.path(R1, "06_atlas/site/data")
J <- fromJSON(file.path(D, "registry.json")); reg <- J$comparisons; str(J$meta)
RG <- fread(file.path(R1, "03_ledger/REGISTRY.tsv"), sep = "\t", quote = "", na.strings = NULL)
reg$pq <- sub("\\.parquet$", ".tsv", RG$atlas_file); reg$panel <- RG$panel
cat("registry: n", nrow(reg), " built all TRUE:", all(reg$built), " atlas ids:", uniqueN(reg$atlas_id), " n==REGISTRY:", all(reg$n == RG$n), " features==REGISTRY:", all(reg$features == RG$features), " source==REGISTRY:", all(reg$source == RG$source), "\n")
print(table(reg$layer, RG$layer)); print(reg[reg$license != "CC BY 4.0", c("id", "license")])
cat("files exist:", all(file.exists(file.path(D, reg$file))), " table files on disk not in registry:", length(setdiff(list.files(file.path(D, "tables")), basename(reg$file))), "\n")
cat("fields with footnote markers '(a)'..:", sum(sapply(reg, function(x) is.character(x) && any(grepl("\\([a-z]\\)$", x)))), "\n")
s6 <- function(x) { o <- sprintf("%.6g", x); o[is.na(x)] <- ""; o }
nm <- reg[reg$layer != "methylome", ]; out <- list(); TAB <- list()
for (r in seq_len(nrow(nm))) {
  P <- fread(file.path(V, "dump", nm$pq[r]), sep = "\t", quote = "", na.strings = "", colClasses = list(character = "feature"), select = c("feature", "effect", "se", "n", "p", "q", "d"))
  Tc <- fread(file.path(V, "tab", sub("tables/", "", sub("\\.gz$", "", nm$file[r]))), sep = "\t", quote = "", na.strings = NULL, colClasses = "character", encoding = "UTF-8")
  P[, feature := enc2utf8(feature)]
  o <- list(id = nm$id[r], rows_pq = nrow(P), rows_tab = nrow(Tc), order_same = nrow(P) == nrow(Tc) && all(P$feature == Tc$feature))
  yo <- grepl("^yousri", nm$panel[r]); E <- copy(P); z <- !is.na(E$se) & E$se == 0; o$se0_pq <- sum(z); E[z, c("effect", "se", "p", "q", "d") := NA_real_]
  o$inf_pq <- sum(sapply(P[, -1], function(x) sum(is.infinite(x))))
  if (grepl("between-arm", nm$design[r])) E[, d := NA_real_]
  numc <- intersect(c("effect", "se", "ci_lo", "ci_hi", "n", "p", "q", "d", "t"), names(Tc))
  o$nonfinite_strings <- sum(sapply(Tc[, ..numc], function(x) sum(x != "" & !is.finite(suppressWarnings(as.numeric(x))))))
  o$se0_tab <- sum(Tc$se != "" & as.numeric(Tc$se) == 0); o$zero_effect_tab <- sum(Tc$effect != "" & as.numeric(Tc$effect) == 0)
  o$d_filled <- sum(Tc$d != ""); o$has_t <- "t" %in% names(Tc)
  if (yo) { o$yousri_empty_ok <- all(Tc$effect == "" & Tc$se == "" & Tc$ci_lo == "" & Tc$ci_hi == "" & Tc$q == "" & Tc$d == ""); o$yousri_filled <- sum(Tc$n != "" & Tc$p != "" & Tc$t != ""); o$valdiff <- NA; o$ci_bad <- NA
  } else { vd <- 0; for (k in c("effect", "se", "p", "q", "d")) { a <- s6(E[[k]]); b <- Tc[[k]]; bad <- a != b; if (any(bad)) { x <- E[[k]][bad]; y <- suppressWarnings(as.numeric(b[bad])); vd <- vd + sum(is.na(x) != is.na(y) | (!is.na(x) & abs(x - y) > 6e-6 * abs(x)), na.rm = TRUE) } }
    vd <- vd + sum(ifelse(is.na(E$n), "", sprintf("%.6g", as.numeric(E$n))) != Tc$n); o$valdiff <- vd
    tq <- if (nm$source[r] == "rebuilt") qt(0.975, pmax(E$n - 1, 1)) else 1.96; lo <- E$effect - tq * E$se; hi <- E$effect + tq * E$se
    tl <- suppressWarnings(as.numeric(Tc$ci_lo)); th <- suppressWarnings(as.numeric(Tc$ci_hi)); tol <- pmax(abs(lo), abs(hi), abs(E$effect), na.rm = TRUE) * 6e-6 + 1e-12
    o$ci_bad <- sum(abs(lo - tl) > tol | abs(hi - th) > tol, na.rm = TRUE) + sum(is.na(lo) != (Tc$ci_lo == "")); o$yousri_empty_ok <- NA; o$yousri_filled <- NA }
  o$license_ok <- all(Tc$license == nm$license[r]); o$meta_ok <- all(Tc$atlas_id == nm$atlas_id[r]) && all(Tc$layer == nm$layer[r]) && all(Tc$comparison == nm$comparison[r])
  o$between <- grepl("between-arm", nm$design[r]); out[[r]] <- as.data.table(o)
  Tc[, `:=`(i = nm$i[r], lay = nm$layer[r])]; TAB[[r]] <- Tc[, c("i", "lay", "feature", "effect", "se", "ci_lo", "ci_hi", "n", "p", "q", "d", if ("t" %in% names(Tc)) "t"), with = FALSE]
}
out <- rbindlist(out, fill = TRUE); fwrite(out, file.path(V, "a3_tables.tsv"), sep = "\t"); options(width = 250)
print(out[, .(tables = .N, rows = sum(rows_tab), rows_match = sum(rows_pq == rows_tab), order_same = sum(order_same), valdiff = sum(valdiff, na.rm = TRUE), ci_bad = sum(ci_bad, na.rm = TRUE), se0_in_parquet = sum(se0_pq), se0_left_in_table = sum(se0_tab), inf_in_parquet = sum(inf_pq), nonfinite_in_tables = sum(nonfinite_strings), zero_effect_left = sum(zero_effect_tab), license_ok = sum(license_ok), meta_ok = sum(meta_ok))])
print(out[se0_pq > 0 | inf_pq > 0 | between | !is.na(yousri_filled) | zero_effect_tab > 0, .(id, rows_tab, se0_pq, se0_tab, inf_pq, between, d_filled, has_t, yousri_empty_ok, yousri_filled, zero_effect_tab)])
# shards of the three older layers against the rebuilt tables
TAB <- rbindlist(TAB, fill = TRUE); TAB[, U := toupper(feature)]
for (L in c("transcriptome", "proteome", "metabolome")) {
  fl <- list.files(file.path(D, "idx", L), full.names = TRUE)
  S <- rbindlist(lapply(fl, function(p) { x <- fromJSON(p, simplifyVector = FALSE); if (!length(x)) return(NULL)
    rbindlist(lapply(names(x), function(k) data.table(KK = k, do.call(rbind, lapply(x[[k]], function(v) vapply(v, function(u) if (is.null(u)) NA_real_ else as.numeric(u), 1)))))) }))
  setnames(S, c("key", "i", "e", "se", "lo", "hi", "n", "p", "q", "d", "t")); Tl <- TAB[lay == L]
  a <- S[, .N, by = .(key, i)]; b <- Tl[, .N, by = .(key = U, i)]; m <- merge(a, b, by = c("key", "i"), all = TRUE)
  cat(L, ": shard files", length(fl), " shard rows", nrow(S), " table rows", nrow(Tl), " (key,comparison) groups with different row counts:", m[is.na(N.x) | is.na(N.y) | N.x != N.y, .N], "\n")
  S[, o := seq_len(.N), by = .(key, i)]; Tl[, o := seq_len(.N), by = .(U, i)]; M <- merge(S, Tl, by.x = c("key", "i", "o"), by.y = c("U", "i", "o"))
  ck <- function(a, b, k) { b <- suppressWarnings(as.numeric(b)); sum(is.na(a) != is.na(b)) + sum(abs(a - b) > (0.51 * 10^(1 - k) + 6e-6) * abs(b), na.rm = TRUE) }
  cat("   value mismatches beyond rounding: effect", ck(M$e, M$effect, 4), " se", ck(M$se.x, M$se.y, 4), " lo", ck(M$lo, M$ci_lo, 4), " hi", ck(M$hi, M$ci_hi, 4), " p", ck(M$p.x, M$p.y, 3), " q", ck(M$q.x, M$q.y, 3), " d", ck(M$d.x, M$d.y, 4), " n", sum(M$n.x != as.numeric(M$n.y), na.rm = TRUE), if ("t.y" %in% names(M)) paste(" t", ck(M$t.x, M$t.y, 4)) else "", "\n")
}
