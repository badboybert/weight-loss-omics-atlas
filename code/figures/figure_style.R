# figure_style.R — Paper B house style for figure TEXT and shared colour meanings (2026-10-06).
# Source it AFTER theme_publication_ckm.R. One implementation, used by every render_*.R: do not copy these
# helpers into a renderer — extend them here instead.
#
# Conventions (match MANUSCRIPT_GM.md):
#   negative numbers  U+2212 minus everywhere (ticks, value labels, annotations)
#   P values          italic capital P, spaced: "P = 0.009", "P = 5 × 10⁻⁵" (needs ggtext for the italic)
#   non-significance  "ns"
#   counts            "n = 1,234" (spaced, thousands separators), "k = 9"
#   layer names       "methylome" for the molecular layer ("methylation" only for the measurement, e.g. Δβ axes)

MINUS <- "−"

# Replace a hyphen-minus that is used as a negative sign (start of string or after a non-alphanumeric, followed by
# a digit or a point) with U+2212. Hyphens inside words ("split-half", "adipose-CR") are left alone.
fig_minus <- function(s) gsub("(?<![A-Za-z0-9])-(?=[0-9.])", MINUS, s, perl = TRUE)

# Drop-in for continuous-scale labels: identical to ggplot2's default (format(x, trim = TRUE, justify = "left"),
# verified against scales::transform_identity()$format on 2026-10-06) except for the minus glyph.
lab_minus <- function(x) {
  r <- format(x, trim = TRUE, justify = "left")
  r[is.na(x)] <- NA
  fig_minus(r)
}

# Signed value label, e.g. fmt_signed(-0.04) -> "−0.04", fmt_signed(0.3, 2, plus = TRUE) -> "+0.30".
fmt_signed <- function(x, digits = 2, plus = FALSE) {
  fig_minus(sprintf(paste0("%", if (plus) "+" else "", ".", digits, "f"), x))
}

# Counts with thousands separators: fmt_n(9564) -> "n = 9,564".
fmt_n <- function(n, prefix = "n = ") paste0(prefix, formatC(n, format = "d", big.mark = ","))

# P value as ggtext markdown/HTML (render with ggtext::geom_richtext or element_markdown):
# fmt_p_md(0.009) -> "<i>P</i> = 0.009"; fmt_p_md(5e-5) -> "<i>P</i> = 5 × 10<sup>−5</sup>".
fmt_p_md <- function(p, digits = 2) {
  if (is.na(p)) return("<i>P</i> = NA")
  if (p >= 0.001) return(paste0("<i>P</i> = ", formatC(p, format = "fg", digits = digits)))
  e <- floor(log10(p)); m <- p / 10^e
  ms <- if (abs(m - round(m)) < 0.05) sprintf("%.0f", round(m)) else sprintf("%.1f", m)
  paste0("<i>P</i> = ", ms, " × 10<sup>", MINUS, abs(e), "</sup>")
}

# Label colour for text printed ON a filled cell/bar: black or white, whichever has the higher WCAG contrast
# against the fill. Vectorised over fill colours.
.rel_lum <- function(col) {
  rgb <- grDevices::col2rgb(col) / 255
  lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ]
}
contrast_text_col <- function(fill) {
  L <- .rel_lum(fill)
  ifelse((L + 0.05) / 0.05 >= 1.05 / (L + 0.05), "black", "white")
}

# Shared colour MEANINGS (keep each meaning on one colour across figures).
REV_COL <- "#1B7837"   # reversible
PER_COL <- "#762A83"   # persistent
UP_COL  <- "#B2182B"   # up / positive direction
DN_COL  <- "#2166AC"   # down / negative direction

# Canonical labels. Determinants follow Table 1 without its "(log)" / "(indicator)" qualifiers.
DET_LABEL <- c(loeuf = "genetic constraint (LOEUF)", n_drug_log = "druggability", n_gwas_log = "GWAS burden",
               tau = "tissue specificity (τ)", arch_nsig = "# cis-eQTL signals", arch_str = "cis-eQTL strength (F)",
               has_arch = "has cis-QTL", causal_nonEGFR = "genetic causal status", is_enzyme = "enzyme",
               is_membrane = "membrane", is_secreted = "secreted", loeuf_miss = "LOEUF missing", tau_miss = "τ missing")
# Transcriptome contexts: full form, and a short form for tight axes ("adip." = adipose).
CONTEXT_LABEL <- c(liver = "liver", liver_bariatric = "liver (bariatric)", adipose_CR = "adipose (CR)",
                   adipose_LCD = "adipose (LCD)", adipose_diet = "adipose (diet)",
                   adipose_diet_exercise = "adipose (diet+exercise)", muscle_metformin = "muscle (metformin)",
                   muscle_exercise = "muscle (exercise)", blood = "blood")
CONTEXT_SHORT <- c(adipose_CR = "adip. CR", adipose_LCD = "adip. LCD")
# Plasma cohorts: BBS (By-Band-Sleeve) and MS bariatric are always written this way.
COHORT_LABEL <- c(BBS = "BBS", MS = "MS bariatric", DiRECT = "DiRECT")
