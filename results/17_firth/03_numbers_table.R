
.libPaths(c("/Users/apple/Desktop/DSH/MHENCR/Rlibs", .libPaths()))
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")

## S19: provenance categories that sum to 242
A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
j <- merge(S[, .(pmid)], A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
map <- c("full text (results, tables, figures)" = "Verified from full text",
         "abstract" = "Derived from abstract",
         "abstract only, no names" = "Abstract listed no names; recovered by name mapping",
         "not found in full text" = "Full text unobtainable",
         "Scopus/WoS record: no automatic extraction" = "Scopus/WoS-only record, no extraction")
j[, category := map[signature_source]]
s19 <- j[, .(n = .N), by = category][order(-n)]
s19[, pct := round(100*n/sum(n), 1)]
s19 <- rbind(s19, data.table(category="TOTAL", n=sum(s19$n), pct=100))
fwrite(s19, "supplementary/S19_member_list_provenance.csv")
print(s19)

## single results table: every number the manuscript may quote
num <- list()
add <- function(key, value, unit, source) num[[length(num)+1]] <<- data.table(metric=key, value=value, unit=unit, source=source)
add("signatures_included","243","count","10c_extraction_accuracy.csv")
add("signatures_analysable","242","count","10b_signature_rescoring.csv")
add("distinct_lncrnas","912","count","10b_published_lncRNA_status.csv")
add("uses","2105","count","10b_published_lncRNA_status.csv")
add("member_list_verified_fulltext",sprintf("%d (%.1f%%)",s19[category=="Verified from full text"]$n, s19[category=="Verified from full text"]$pct),"n (%)","S19")
add("member_list_from_abstract",sprintf("%d (%.1f%%)",sum(s19[grepl("abstract",category,ignore.case=TRUE)]$n),round(100*sum(s19[grepl("abstract",category,ignore.case=TRUE)]$n)/242,1)),"n (%)","S19")
add("reporting_item_I1_yes","46 (18.9%)","n (%)","S14")
add("uses_below_1tpm","58.8 (54.7-63.8)","% (95% CI clustered)","S17")
add("uses_below_1tpm_naive","58.8 (56.7-60.9)","% (95% CI naive)","S17")
add("uses_clean_replication","9.5 (3.9-15.6)","% (95% CI clustered)","S17")
add("uses_below_0.1tpm","19.2","%","S18"); add("uses_below_0.5tpm","44.1","%","S18")
add("uses_below_5tpm","94.3","%","S18")
add("signatures_testable","61 (25.2%, 20.2-31.0)","n (%, Wilson CI)","S17")
add("signatures_exceed_95th_percentile","27.9 (18.2-40.2)","% (Wilson CI)","S17")
add("signatures_exceed_95th_fulltext_only","22.2 (9.0-45.2)","% (Wilson CI)","S17")
add("published_vs_never_OR","1.19 (0.85-1.67), p=0.31","OR (95% CI)","10d_published_given_TCGA_significance.csv")
add("extval_Main_strict_firth","9.18 (2.00-88.55), p=0.0026","OR (95% CI)","17_firth")
add("extval_S1_strict_firth","2.95 (1.50-6.14), p=0.0014","OR (95% CI)","17_firth")
add("extval_Main_textmined_firth","4.79 (1.27-26.31), p=0.0187","OR (95% CI)","17_firth")
add("extval_crude_diff_S1","23.5 pp (9.7-36.2)","percentage points","17_firth")
add("mhencr_TCGA_HR","0.806 (0.697-0.933), p=0.0039","HR (95% CI)","RESULTS_MASTER 8")
add("mhencr_external_only_HR","0.774 (0.634-0.943), p=0.011","HR (95% CI)","S10")
add("lusc_HR","0.963 (0.833-1.112), p=0.60","HR (95% CI)","results/15_lusc")
N <- rbindlist(num)
fwrite(N, "results/NUMBERS.csv")
cat("\nNUMBERS.csv rows:", nrow(N), "\n")
