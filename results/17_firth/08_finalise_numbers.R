
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
j <- merge(S[, .(pmid)], A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
map <- c("full text (results, tables, figures)"="Verified from full text",
         "abstract"="Derived from abstract: members listed in the abstract",
         "abstract only, no names"="Derived from abstract: abstract named no members, list recovered by name mapping",
         "not found in full text"="No full text available",
         "Scopus/WoS record: no automatic extraction"="No full text available")
j[, category := map[signature_source]]
s19 <- j[, .(n=.N), by=category][order(-n)]
s19[, pct := round(100*n/sum(n),1)]
s19 <- rbind(s19, data.table(category="TOTAL", n=sum(s19$n), pct=100))
fwrite(s19, "supplementary/S19_member_list_provenance.csv")
free <- s19[category=="Verified from full text"]$n
abst <- sum(s19[grepl("^Derived from abstract", category)]$n)
cat("verified full text:", free, "| abstract-based (either sub-category):", abst, sprintf("(%.1f%%)", 100*abst/242), "\n")
print(s19)

## extend the numbers table
N <- fread("results/NUMBERS.csv")
addrow <- function(m,v,u,s) N <<- rbind(N, data.table(metric=m, value=v, unit=u, source=s))
addrow("member_list_abstract_combined", sprintf("%d (%.1f%%)", abst, round(100*abst/242,1)), "n (%)", "S19")
addrow("member_list_no_fulltext", sprintf("%d (%.1f%%)", 242-free-abst, round(100*(242-free-abst)/242,1)), "n (%)", "S19")
addrow("extval_Main_firth_adjusted_size", "4.42 (1.12-24.98), p=0.033", "OR (95% CI)", "17_firth")
addrow("extval_cluster_boot_by_paper", "OR 2.5-97.5% 1.45-31.61; lower bound >1 in 62.5% of fits", "bootstrap", "17_firth")
addrow("extval_shared_lncRNA_components", "2 components; largest holds 60 of 61 signatures", "count", "17_firth")
addrow("size_vs_replication", "Q1 50.0%, Q2 66.7%, Q3 73.3%, Q4 93.3%; linear p=0.022, quadratic p=0.443", "%", "17_firth")
fwrite(N, "results/NUMBERS.csv")
cat("\nNUMBERS.csv rows:", nrow(N), "\n")
