A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
WLO <- "<PROJECT>"; TX <- file.path(WLO, "data/transcriptome"); V <- file.path(A04, "verify_c11")
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
cB <- function(expr, sym, base) { ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]
  o <- order(-rowMeans(e[, base, drop = FALSE])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ] }
pst <- function(D) { n <- ncol(D); m <- rowMeans(D); sd <- sqrt(rowSums((D - m)^2) / (n - 1)); d <- ifelse(sd > 0, m / sd, 0)
  p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH"), m = m) }
agree <- function(A, B) { a <- pst(A); b <- pst(B); disc <- a$q < 0.05; k <- sum(disc); rho <- cor(rank(a$d), rank(b$d))
  same <- sign(a$d[disc]) == sign(b$d[disc])
  c(k = k, rho = rho, same_sign = if (k) mean(same) else NA, same_sig = if (k) mean(same & b$p[disc] < 0.05) else NA,
    chance = if (k) { fa <- mean(a$d[disc] > 0); fb <- mean(b$d > 0); fa * fb + (1 - fa) * (1 - fb) } else NA) }
rp <- function(f) read.delim(file.path(A04, "effects", paste0(f, ".pairs.tsv")), colClasses = "character", stringsAsFactors = FALSE)
