# Shared figure style after the C55 readers (K33). Family colours are used for intervention families only;
# BACK/SAME_DIR are the pair for directions and arms. Titles 9 pt, tick numbers and row labels 7 pt, panel letters 11 pt bold.
suppressMessages(library(ggtext))
FAMCOL <- c("Diet or lifestyle" = "#D55E00", "Bariatric surgery" = "#0072B2", "Diet and surgery" = "#555555", "Drug" = "#B5569A", "Exercise" = "#009E73")
BACK <- "#5E3C99"; SAME_DIR <- "#A67400"; CHANCE <- "grey45"
theme_c55 <- function() theme_publication_ckm() + theme(axis.text = element_text(size = 7, colour = "black"), axis.title.x = element_text(size = 9, margin = margin(t = 3)), axis.title.y = element_text(size = 9, margin = margin(r = 3)))
ETAL <- function(x) gsub("\\b(Vink|Kerr|Yousri|Van Bussel|Campbell|Magkos|Lefebvre)\\b(?! et al)", "\\1 et al.", x, perl = TRUE)
