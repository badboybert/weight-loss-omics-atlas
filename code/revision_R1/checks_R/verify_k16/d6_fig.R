suppressMessages(library(data.table))
f <- fread("05_figures/data/fig4b.tsv"); cat("fig4b n", nrow(f), "\n"); print(f[, .N, by=late])
cat("late sign vs 2y sign consistency: moved back = opposite sign of t_late vs t_2y:\n"); print(f[, .N, by=.(late, opp=sign(t_2y)!=sign(t_late))])
for (x in c("fig5a","fig5b","fig6a","fig6b","fig3b","fig2b","fig2a","fig1a","fig7a")) { d <- fread(paste0("05_figures/data/",x,".tsv")); cat("\n==",x, nrow(d), "\n"); print(head(d,8)) }
