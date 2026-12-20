suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
r <- rbind(fread(file.path(R1,"03_ledger/REGISTRY.tsv")), fread(file.path(R1,"03_ledger/REGISTRY_validation.tsv")))
cat("comparisons",nrow(r)," distinct panel strings",uniqueN(r$panel),"\n")
r[, tg := fifelse(tissue=="subcutaneous adipose","Adipose tissue",fifelse(tissue=="liver","Liver",fifelse(tissue=="skeletal muscle","Skeletal muscle",fifelse(tissue%in%c("plasma","serum"),"Plasma or serum","Blood cells"))))]
i <- tolower(r$intervention)
r[, fam := fifelse(comparison=="diet route","Diet or lifestyle", fifelse(comparison=="surgery route","Bariatric surgery",
  fifelse(grepl("^diet \\(28\\)",i),"Diet and surgery",
  fifelse(grepl("surgery|bypass|sleeve|gastrectomy",i),"Bariatric surgery",
  fifelse(grepl("semaglutide|metformin|liraglutide|empagliflozin|dapagliflozin",i) & !grepl("training",i),"Drug",
  fifelse(grepl("training|exercise",i) & !grepl("^diet or diet",i),"Exercise","Diet or lifestyle"))))))]
print(unique(r[,.(intervention,fam)])[order(fam)], nrow=60)
r[, lay := fifelse(layer=="methylation","Methylome",paste0(toupper(substr(layer,1,1)),substr(layer,2,99)))]
mine <- r[,.(mine=.N),by=.(layer=lay,tissue_group=tg,family=fam)]
f <- fread(file.path(R1,"05_figures/data/fig7a.tsv")); x <- merge(f,mine,all=TRUE); print(x); cat("all equal:",all(x$comparisons==x$mine, na.rm=FALSE),"\n")
print(r[,.N,by=.(lay,tg)]); print(r[,.N,by=fam])
r[, key := sub("yousri_rygb_12yr","yousri_rygb_2yr",panel)]; cat("panels (yousri visits merged):",uniqueN(r$key),"\n")
r[, acc := toupper(regmatches(panel, regexpr("gse[0-9]+|GSE[0-9]+", panel)) [1]), by=seq_len(nrow(r))]
print(r[!is.na(acc), .(layers=uniqueN(layer), keys=uniqueN(key)), by=acc][keys>1])
