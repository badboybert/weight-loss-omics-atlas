library(data.table); library(jsonlite)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; V <- file.path(R1,"04_analysis/verify_atlas3")
reg <- fromJSON(file.path(R1,"06_atlas/site/data/registry.json")); C <- as.data.table(reg$comparisons); rg <- fread(file.path(R1,"03_ledger/REGISTRY.tsv")); stopifnot(nrow(C)==49, nrow(rg)==49)
C[, `:=`(panel=rg$panel, atlas_file=rg$atlas_file, rfeat=rg$features, rn=rg$n)]
ck <- file.path(V,"s4_result.tsv"); done <- if (file.exists(ck)) fread(ck, sep="\t") else NULL
rel <- function(a,b){ok <- !is.na(a)&!is.na(b); if(!any(ok)) return(0); max(abs(a[ok]-b[ok])/pmax(abs(b[ok]),1e-300))}
for (i in seq_len(nrow(C))) { id <- C$id[i]; if (!is.null(done) && id %in% done$id) next
  s <- fread(text=readLines(gzfile(file.path(R1,"06_atlas/site/data",C$file[i]))), sep="\t", quote="", na.strings="", colClasses=list(character="feature"))
  p <- fread(file.path(V,"pq_dump",sub("\\.parquet$",".csv",C$atlas_file[i])), na.strings="", colClasses=list(character="feature"))
  num <- intersect(c("effect","se","ci_lo","ci_hi","n","p","q","d","t"), names(s)); cls <- sapply(s[, ..num], class)
  nonfin <- sum(sapply(num, function(k) if (is.numeric(s[[k]])) sum(is.infinite(s[[k]])|is.nan(s[[k]])) else sum(!is.na(s[[k]]))))
  ys <- grepl("^yousri", C$panel[i]); bbs <- C$panel[i]=="bbs_metabolon"; ba <- grepl("between-arm", C$design[i])
  r <- data.table(id=id, layer=C$layer[i], rows_site=nrow(s), rows_pq=nrow(p), reg_features=C$features[i], order_same=nrow(s)==nrow(p) && all(s$feature==p$feature),
    cols=paste(names(s),collapse=","), nonnum_cols=paste(names(cls)[!cls %in% c("numeric","integer","logical")],collapse=","), nonfinite=nonfin)
  if (r$order_same) { z <- !is.na(p$se) & p$se==0
    for (k in c("effect","se","p","q","d","n")) { a <- as.numeric(s[[k]]); b <- as.numeric(p[[k]]); b[is.infinite(b)|is.nan(b)] <- NA
      r[[paste0(k,"_rel")]] <- rel(a,b); r[[paste0(k,"_NAsite_only")]] <- sum(is.na(a)&!is.na(b)); r[[paste0(k,"_NApq_only")]] <- sum(!is.na(a)&is.na(b)) }
    r$se0 <- sum(z); r$between_arm <- ba; r$n_site <- paste(head(sort(unique(s$n)),4),collapse="/"); r$n_reg <- C$n[i]; r$pq_inf <- sum(sapply(p[,.(effect,se,p,q,d)], function(v) sum(is.infinite(v))))
    tq <- if (C$source[i]=="rebuilt") qt(0.975, pmax(s$n-1,1)) else 1.96
    r$ci_rel <- max(rel(s$ci_lo, s$effect-tq*s$se), rel(s$ci_hi, s$effect+tq*s$se))
    r$p_range_bad <- sum(s$p<0|s$p>1, na.rm=TRUE)+sum(s$q<0|s$q>1,na.rm=TRUE)+sum(s$se<0,na.rm=TRUE)
    r$time_const <- if ("time_to_post" %in% names(s)) uniqueN(s$time_to_post)==1 && s$time_to_post[1]==C$time_to_post[i] && s$sampling_phase[1]==C$sampling_phase[i] && s$license[1]==C$license[i] else NA
    # assay_row
    r$has_assay <- "assay_row" %in% names(s); m <- p[, .N, by=feature]; r$dup_features <- sum(m$N>1); r$dup_rows <- sum(m$N[m$N>1])
    if (r$has_assay) { kk <- p[, k:=seq_len(.N), by=feature][, m:=.N, by=feature]; exp <- ifelse(kk$m>1, paste(kk$k,"of",kk$m), ""); got <- ifelse(is.na(s$assay_row),"",s$assay_row)
      r$assay_mismatch <- sum(exp!=got); r$assay_marked <- sum(got!="")
      dd <- p[m>1]; r$exact_dup_rows <- sum(duplicated(dd[,.(feature,effect,se,p)])); r$sorted_by_feature <- !is.unsorted(p$feature); r$sorted_by_p <- !is.unsorted(p$p, na.rm=TRUE)
      r$case_variant_groups <- p[, .(u=toupper(feature))][, uniqueN(p$feature[.I]), by=u][V1>1, .N]
      if (nrow(dd)) fwrite(cbind(id=id, dd[order(feature,k)]), file.path(V,"s4_dups.tsv"), sep="\t", append=TRUE)
    } }
  saveRDS(r, file.path(V, paste0("s4_part_", i, ".rds"))); cat(i, id, nrow(s), "\n"); rm(s,p); gc(FALSE) }
A <- rbindlist(lapply(list.files(V, "^s4_part_.*rds$", full.names=TRUE), readRDS), fill=TRUE); A <- A[match(C$id, id)]; fwrite(A, ck, sep="\t")
options(width=250); cat("rows", nrow(A), " order_same", sum(A$order_same), " rows==reg", sum(A$rows_site==A$reg_features), " nonfinite", sum(A$nonfinite), " nonnum", sum(A$nonnum_cols!=""), " p_range_bad", sum(A$p_range_bad), " pq_inf", sum(A$pq_inf), "time_const", sum(A$time_const, na.rm=TRUE), sum(is.na(A$time_const)), "\n")
print(A[, .(id=substr(id,1,45), effect_rel, se_rel, p_rel, q_rel, d_rel, n_rel, ci_rel, se0, between_arm, eNA=effect_NAsite_only, pNA=p_NAsite_only, qNA=q_NAsite_only, dNA=d_NAsite_only, nNA=n_NAsite_only, xNA=effect_NApq_only+se_NApq_only+p_NApq_only+q_NApq_only+d_NApq_only+n_NApq_only, n_site, n_reg)])
print(A[layer=="proteome", .(id=substr(id,1,45), rows_site, has_assay, dup_features, dup_rows, assay_marked, assay_mismatch, exact_dup_rows, sorted_by_feature, sorted_by_p, case_variant_groups)])
print(A[layer!="proteome", .(sum(dup_features), sum(has_assay)), by=layer]); print(unique(A[,.(layer,cols)]))
