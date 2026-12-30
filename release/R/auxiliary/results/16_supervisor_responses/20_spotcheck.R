
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
dir.create("docs/reviewer_pack_v2", showWarnings=FALSE)
set.seed(2026)

S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- merge(S, A[, .(pmid, title, journal, year)], by=c("pmid","year"), all.x=TRUE, suffixes=c("","_a"))
pick <- S[sample(.N, 10)]
out <- pick[, .(pmid, year = year, journal = journal,
                n_members = n_members,
                members_first6 = substr(gsub(";", ", ", members), 1, 160),
                n_measured = n_measured, testable = testable,
                replicates_externally = replicates_externally,
                TCGA_HR = TCGA_HR, TCGA_p = TCGA_p,
                title = substr(title, 1, 90))]
fwrite(out, "docs/reviewer_pack_v2/SPOT_CHECK_SIGNATURES.csv")

nums <- data.table(
  item = c("Records after de-duplication","Full texts assessed","Signatures included","Analysable signatures",
           "Distinct lncRNAs","lncRNA-signature uses","Uses below 1 TPM (TCGA-LUAD)",
           "Signatures testable in all three cohorts","Signatures above 95th percentile of random sets",
           "Inclusion-in-signature OR (adjusted)","Median reporting score","Tumours across three cohorts"),
  expected = c("1,076","429","243","242","912","2,105","58.8% (95% CI 54.7-63.8)",
               "25.2% (61/242)","27.9% (17/61)","1.19 (0.85-1.67)","3.3 of 6","813"),
  where = c("Proposal section 5.1 / slide 4","Proposal 5.1 / slide 4","Proposal 5.1 / slide 4","Proposal 5.1 / slide 4",
            "Proposal 5.1","Proposal 5.1","Proposal 5.4 / slide 5","Proposal 5.5 / slide 6",
            "Proposal 5.5 / slide 6","Proposal 5.6 / slide 7","Proposal 5.8 / slide 8","Proposal Table 2 / slide 4"))
fwrite(nums, "docs/reviewer_pack_v2/SPOT_CHECK_NUMBERS.csv")
cat("wrote spot-check sheets\n")
print(head(out[, .(pmid, year, n_members)], 3))
