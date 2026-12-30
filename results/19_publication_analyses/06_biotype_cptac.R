
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table)})
strip <- function(x) sub("\\..*$", "", x)

se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.frame(rowData(se))
tcg_type <- setNames(as.character(rd$gene_type), strip(rownames(se)))

C <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
tum <- C$meta$sample_type == "Primary Tumor"
med_c <- apply(C$tpm[, tum, drop=FALSE], 1, median, na.rm=TRUE)
ids_c <- strip(rownames(C$tpm))
cpt <- data.table(id=ids_c, type=unname(tcg_type[ids_c]), med_cptac=med_c)
cpt <- cpt[!duplicated(id)]

con <- gzfile("data/gencode.v22.long_noncoding_RNAs.gtf.gz", "r")
gl <- readLines(con); close(con)
gl <- gl[grepl("\tgene\t", gl)]
v22 <- data.table(id=strip(sub('.*gene_id "([^"]+)".*', "\\1", gl)),
                  biotype=sub('.*gene_type "([^"]+)".*', "\\1", gl))
v22 <- v22[!duplicated(id)]
cat("v22 genes:", nrow(v22), "\n")

P <- fread("results/19_publication_analyses/03_purity_proliferation_by_gene.csv")
C10 <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
P <- merge(P, C10[, .(lncRNA, id)], by="lncRNA", all.x=TRUE)
P <- merge(P, cpt[, .(id, med_cptac)], by="id", all.x=TRUE)
P <- merge(P, v22, by="id", all.x=TRUE)

cat("biotype matched:", sum(!is.na(P$biotype)), "of", nrow(P), "| CPTAC matched:", sum(!is.na(P$med_cptac)), "\n")
print(sort(table(P$biotype, useNA="ifany"), decreasing=TRUE))
P[, ratio := med_cptac / median_all]
grp <- P[, .(n=.N, tcga_median=median(median_all, na.rm=TRUE), cptac_median=median(med_cptac, na.rm=TRUE),
             ratio_median=median(ratio, na.rm=TRUE),
             pct_below1_tcga=100*mean(median_all < 1, na.rm=TRUE),
             pct_below1_cptac=100*mean(med_cptac < 1, na.rm=TRUE)), by=biotype][order(-n)]
print(grp)
fwrite(grp, "results/19_publication_analyses/06_biotype_cptac.csv")
fwrite(P[, .(lncRNA, id, biotype, median_all, med_cptac, ratio)], "results/19_publication_analyses/06_biotype_by_gene.csv")
