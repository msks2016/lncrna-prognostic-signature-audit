
suppressPackageStartupMessages({library(data.table); library(survival)})
setwd("/Users/apple/Desktop/DSH/MHENCR/results/15_lusc")

fl <- fread("lusc_files.csv")
files <- list.files("tpm", full.names = TRUE)
tp <- rbindlist(lapply(files, function(f) {
  x <- fread(f, header = FALSE, sep = "\t", colClasses = "character")
  if (!nrow(x)) return(NULL)
  data.table(file_id = x$V1[1], tpm = as.numeric(x$V2[1]))
}))
cat("files parsed:", nrow(tp), "of", nrow(fl), "\n")
d <- merge(fl, tp, by = "file_id")
# one value per case: primary tumour preferred, then mean
d[, is_primary := sample_type == "Primary Tumor"]
setorder(d, case_id, -is_primary)
d <- d[, .(tpm = mean(tpm, na.rm = TRUE), sample_type = sample_type[1]), by = case_id]
cat("cases with expression:", nrow(d), "\n")

cl <- fread("lusc_clinical.csv")
cl[, t := fifelse(!is.na(days_to_death) & days_to_death > 0, as.numeric(days_to_death),
                  as.numeric(days_to_last_follow))]
cl[, e := fifelse(tolower(vital) == "dead" | (!is.na(days_to_death) & days_to_death > 0), 1, 0)]
cl[, t := t / 30.44]
m <- merge(d, cl[, .(case_id, t, e, stage, age_days, sex)], by = "case_id")
m <- m[is.finite(t) & t > 0]
cat("with survival:", nrow(m), " deaths:", sum(m$e == 1), "\n")
cat("MHENCR TPM: median", round(median(m$tpm, na.rm=TRUE), 2), " detected >0:", round(100*mean(m$tpm > 0, na.rm=TRUE), 1), "%\n")

m[, x := log2(tpm + 1)]
fit <- coxph(Surv(t, e) ~ scale(x), data = m)
cf <- summary(fit)$coefficients
cat(sprintf("\nTCGA-LUSC  MHENCR per SD (log2 TPM+1): HR %.3f (%.3f-%.3f), p = %.4f  [n=%d, events=%d]\n",
            exp(cf[1,1]), exp(cf[1,1]-1.96*cf[1,3]), exp(cf[1,1]+1.96*cf[1,3]), cf[1,5], nrow(m), sum(m$e)))

m[, stage2 := fifelse(grepl("^Stage I[AB]?$|^Stage I ", stage), "I",
             fifelse(grepl("^Stage II", stage), "II", fifelse(grepl("^Stage III", stage), "III",
             fifelse(grepl("^Stage IV", stage), "IV", NA_character_))))]
mm <- m[!is.na(stage2)]
fit2 <- coxph(Surv(t, e) ~ scale(x) + stage2, data = mm)
cf2 <- summary(fit2)$coefficients
cat(sprintf("adjusted for stage:            HR %.3f (%.3f-%.3f), p = %.4f  [n=%d]\n",
            exp(cf2[1,1]), exp(cf2[1,1]-1.96*cf2[1,3]), exp(cf2[1,1]+1.96*cf2[1,3]), cf2[1,5], nrow(mm)))

cat("\nby stage:\n")
print(m[!is.na(stage2), .(n = .N, deaths = sum(e), median_tpm = round(median(tpm, na.rm=TRUE),1)), by = stage2][order(stage2)])
fwrite(m, "lusc_mhencr_analysis.csv")
