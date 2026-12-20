suppressMessages(library(data.table)); V <- "."
tabs <- readRDS("genetabs.rds"); tr <- tabs[layer == "transcriptome"]
cat("SCD search, transcriptome: rows measured as SCD", tr[toupper(feature) == "SCD", .N], "in", tr[toupper(feature) == "SCD", uniqueN(sub("__.*", "", cid))], "panels; rows added for SLC22A5", tr[toupper(feature) == "SLC22A5", .N], "\n")
h <- readRDS("hgnc.rds"); print(h$ap[symbol %in% c("SLC22A5", "SCD"), .(symbol, prev_symbol, alias_symbol)])
P <- fread("dump/gse114763_muscle_detraining__baseline_to_post.tsv", sep = "\t", quote = "", na.strings = "", select = c("feature", "effect")); Tc <- fread("tab/seaborne_muscle_dnam__baseline_to_post.tsv", sep = "\t", quote = "", colClasses = "character", select = c("feature", "effect"))
a <- sprintf("%.6g", P$effect); b <- a != Tc$effect; print(head(data.table(P[b], r = a[b], tab = Tc$effect[b]), 5)); print(table(Tc$effect[b]))
for (f in c("gse60655_muscle_exercise", "gse193730_blood_exercise", "predimed", "benton_sat")) { P <- fread(paste0("dump/", f, "__baseline_to_post.tsv"), sep = "\t", quote = "", na.strings = "", select = c("effect", "q", "p")); cat(f, " q range", range(P$q, na.rm = TRUE), " q<0.05:", sum(P$q < 0.05, na.rm = TRUE), " q==1:", sum(P$q == 1, na.rm = TRUE), " p present:", sum(!is.na(P$p)), "\n") }
