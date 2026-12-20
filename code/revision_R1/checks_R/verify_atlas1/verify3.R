suppressMessages({library(data.table); library(jsonlite)})
options(width=220, warn=1)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; SITE <- file.path(R1, "06_atlas/site/data")
V <- readRDS("v1.rds"); A <- V$ALL; reg <- V$reg; C <- V$C
cat("== non-finite values in inputs ==\n"); print(A[is.infinite(effect)|is.infinite(se)|is.infinite(d)|is.infinite(p)|is.infinite(q), .(cid, feature, effect, se, n, p, q, d)])
cat("p outside [0,1]:", A[!is.na(p) & (p<0|p>1), .N], " q outside:", A[!is.na(q) & (q<0|q>1), .N], " se<=0:", A[!is.na(se) & se<=0, .N], " n<2:", A[n<2,.N], "\n"); print(A[!is.na(se) & se<=0, .N, by=cid])
cat("== d vs effect/(se*sqrt(n)) per comparison (median ratio), to see what d is ==\n")
print(A[!is.na(d) & !is.na(se) & se>0, .(med_ratio=median(d/(effect/(se*sqrt(n))), na.rm=TRUE), iqr=IQR(d/(effect/(se*sqrt(n))), na.rm=TRUE)), by=cid][abs(med_ratio-1)>0.01 | iqr>0.01])
cat("== proteome feature namespaces ==\n"); print(A[layer=="proteome", .(n=.N, uniprot_like=sum(grepl("^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$", feature)), ex=paste(head(feature,4), collapse=";")), by=cid])
cat("== date-like symbols by comparison ==\n"); print(A[grepl("^[0-9]{1,2}-(Mar|Sep|Dec|Oct|Feb|Nov|Apr|Jun)$", feature, ignore.case=TRUE), .(N=.N, ex=paste(head(feature,3),collapse=";")), by=cid])
cat("\n== Q4 registry ==\n")
af <- fread(file.path(R1,"01_tables_out/2026-12-11_K17_reply-to-C24/ADDITIONAL_FILE_all_panels_draft9.tsv"), sep="\t", quote="", colClasses="character", header=TRUE, na.strings=NULL, encoding="UTF-8")
idm <- fread(file.path(R1,"01_tables_out/2026-12-10_K13_reply-to-C19/ATLAS_ID_map.tsv"), sep="\t", quote="", colClasses="character", header=TRUE); setnames(idm, c("name","legacy","id"))
J <- rbindlist(lapply(C, function(x) as.data.table(x)), fill=TRUE); cat("fields:", paste(names(J), collapse=", "), "\n")
cat("meta:", toJSON(fromJSON(file.path(SITE,"registry.json"))$meta, auto_unbox=TRUE), "\n")
cat("comparisons:", nrow(J), " distinct atlas_id:", uniqueN(J$atlas_id), " distinct names:", uniqueN(J$name), " counting Yousri once:", uniqueN(sub("_(2y|12y)$","",J$atlas_id)), "\n")
J[, legacy := reg$panel]; J[, exp_id := idm$id[match(legacy, idm$legacy)]]
cat("atlas_id == approved id for the legacy panel:", all(J$atlas_id==J$exp_id), "; ID-map ids all in AF:", all(idm[id!="not in the atlas", id] %in% af$`Atlas ID`), "; map name == AF Panel:", all(idm[id!="not in the atlas", name] == af$Panel[match(idm[id!="not in the atlas", id], af$`Atlas ID`)]), "\n")
a <- af[match(J$atlas_id, `Atlas ID`)]
chk <- function(lbl, x, y) { bad <- which(x != y); cat(sprintf("%-28s mismatches: %d\n", lbl, length(bad))); if (length(bad)) print(unique(data.table(id=J$id[bad], registry=x[bad], reference=y[bad]))) }
chk("name vs AF Panel", J$name, a$Panel); chk("set vs AF Analysis set", J$set, a$`Analysis set`); chk("set vs REGISTRY set", J$set, reg$set)
chk("citation vs AF Source", J$citation, a$Source); chk("accession vs AF Accession", J$accession, a$Accession); chk("family vs AF family", J$family, a$`Intervention family`)
chk("intervention vs AF", J$intervention, a$`Intervention as analyzed`); chk("time_to_post vs AF", J$time_to_post, a$`Post-intervention sample`); chk("sampling_phase vs AF", J$sampling_phase, a$`Sampling phase`); chk("identity_check vs AF", J$identity_check, a$`Identity check`)
chk("layer vs AF Omic layer", J$layer, a$`Omic layer`); chk("layer vs REGISTRY", J$layer, reg$layer); chk("tissue vs AF Tissue", J$tissue, a$Tissue); chk("tissue vs REGISTRY", J$tissue, reg$tissue)
chk("n vs REGISTRY", as.character(J$n), reg$n); chk("features vs REGISTRY", as.character(J$features), reg$features); chk("comparison vs REGISTRY", J$comparison, reg$comparison); chk("source vs REGISTRY", J$source, reg$source); chk("effect_unit vs REGISTRY", J$effect_unit, reg$effect_unit)
cat("AF 'n analyzed' beside registry n:\n"); print(unique(data.table(id=J$id, n=J$n, AF_n=a$`n analyzed`))[!mapply(function(n, s) grepl(paste0("(^|[^0-9])", n, "([^0-9]|$)"), s), n, AF_n)])
cat("licences:\n"); print(J[, .N, by=.(license)]); print(J[license!="CC BY 4.0", .(id, license)])
cat("bbs metabolon / PRIDE panel licence + built flags:\n"); print(J[grepl("bybandsleeve_serum_metab|weweralbrechtsen", id), .(id, license, accession, citation)]); print(J[, .N, by=.(layer, built)])
cat("legacy names anywhere in registry.json values:\n"); txt <- readLines(file.path(SITE,"registry.json"), encoding="UTF-8"); leg <- unique(c(idm$legacy, sub(" \\(.*$","",idm$legacy), reg$panel, sub("__.*$","",reg$atlas_file)))
leg <- leg[leg!="not in the atlas"]; for (l in leg) { h <- grep(l, txt, fixed=TRUE, value=TRUE); if (length(h)) cat("  ", l, ":", length(h), "lines; e.g.", trimws(h[1]), "\n") }
cat("other suspicious tokens:\n"); for (l in c("gse[0-9]+_", "_table", "reversal_", "yousri_rygb", "legacy", "\\(a\\)|\\(a, k\\)|\\([a-z]\\)$", "NR", "D[0-9]{2}\\b", "draft", "the manuscript")) { h <- grep(l, txt, value=TRUE, perl=TRUE); if (length(h)) cat("  /", l, "/:", length(h), "lines; e.g.", trimws(h[1]), "\n") }
print(J[, .(id, family, set, n, time_to_post=substr(time_to_post,1,60))])
cat("Kerr intervention:", unique(J[atlas_id=="kerr_adipose_rna", intervention]), "\n")
