## Per-sample tables of data/ from the upstream outputs (no beta values; see data/README.md for the columns).
## Usage: Rscript make_data.R <run>/analysis_v2 <gse287331 LP csv> <out data dir>
suppressMessages(library(data.table))
a <- commandArgs(TRUE); A <- a[1]; O <- a[3]; dir.create(O, FALSE, TRUE)
rd <- function(...) fread(file.path(A, ...))

## TCGA-BRCA: Horvath LP, purity, PAM50 (B2) and tumour covariates (B5: aneuploidy, TMB, TP53, epiTOC2)
tc <- rd("B2_v2/results_v2/TCGA_joined_sample_covariates_v2.csv")[!is.na(sample_id),
        .(sample_id, patient_id, region, age, horvath_lp = clock_score, CPE, ABSOLUTE, pam50, NL)]
cv <- rd("B5_v2/results_v2/TCGA_B5_joined_covariates_v2.csv")[region == "TU", .(sample_id, aneuploidy, tmb,
        TP53 = fifelse(TP53 == "Nonsynonymous_mutation", 1L, fifelse(TP53 == "No_recorded_nonsynonymous_mutation", 0L, NA_integer_)), epiTOC2)]
fwrite(merge(tc, cv, by = "sample_id", all.x = TRUE, sort = FALSE), file.path(O, "tcga_brca_horvath.csv"))

## GSE287331: Horvath LP of all samples (rule gse_lp)
stopifnot(file.copy(a[2], file.path(O, "gse287331_horvath.csv"), overwrite = TRUE))

## GSE287331 preprocessing check (B3): source-study SeSAMe, Noob, Noob + BMIQ
b <- rd("B3_v2/results_v2/B3_Horvath_scores_v2.csv")
fwrite(b[mask == "native_availability", .(sample_id = idat, patient_id = patient, region, age, pipeline, horvath_lp = lp)],
       file.path(O, "gse287331_preprocessing.csv"))

## Six clocks (B4) and their CpG coverage
mt <- rd("B4_v2/results_v2/TCGA_analysis_scores_v2.csv"); mg <- rd("B4_v2/results_v2/GSE_analysis_scores_v2.csv")
mc <- rbind(mt[, .(cohort = "TCGA-BRCA", sample_id, patient_id, region = ifelse(region == "TU", "TU", "N"), age, clock, score, unit)],
            mg[, .(cohort = "GSE287331", sample_id, patient_id = as.character(patient_id), region = ifelse(region == "TU", "TU", "N"), age, clock, score, unit)])
mc[clock == "PC_Horvath", clock := "PC-Horvath"]; mc[clock == "SkinBlood", clock := "Skin and blood"]
fwrite(mc, file.path(O, "multiclock_scores.csv"))
cg <- rd("B4_v2/results_v2/clock_coverage_summary_v2.csv")
cg[clock == "PC_Horvath", clock := "PC-Horvath"]; cg[clock == "SkinBlood", clock := "Skin and blood"]
## Horvath rows: median number of clock CpGs per sample set to reference values in the clock-scoring step
## (29 of 353 in TCGA-BRCA, 19 of 353 in the GSE287331 Noob + BMIQ data), as reported in Supplementary Table S1.
hv <- data.table(cohort = c("TCGA-BRCA", "GSE287331"), clock = "Horvath", n_required = 353L, imputed_median = c(29L, 19L))
hv[, fraction_median := imputed_median / n_required]
fwrite(rbind(hv, cg[, .(cohort, clock, n_required, imputed_median, fraction_median)]), file.path(O, "multiclock_coverage.csv"))
for (f in sort(list.files(O, pattern = "csv$", full.names = TRUE))) cat(basename(f), nrow(fread(f)), "rows", unname(tools::md5sum(f)), "\n")
