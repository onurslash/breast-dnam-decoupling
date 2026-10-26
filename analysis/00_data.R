## Load the shipped per-sample tables into analysis-ready objects.
tcga_all <- fread("data/tcga_brca_horvath.csv")[!is.na(age)]
gse_all  <- fread("data/gse287331_horvath.csv", colClasses = list(character = "patient_id"))
prep     <- fread("data/gse287331_preprocessing.csv", colClasses = list(character = "patient_id"))
mclock   <- fread("data/multiclock_scores.csv", colClasses = list(character = "patient_id"))
mcover   <- fread("data/multiclock_coverage.csv")

## Joint-model input: TCGA tumours need purity and subtype; benign samples are labelled "AN" (adjacent normal).
tcga_joint <- function(pur) {
  d <- tcga_all[region == "N" | (region == "TU" & is.finite(NL) & is.finite(get(pur)) & get(pur) > 0 & get(pur) <= 1)]
  d[, .(patient = patient_id, sample = sample_id, region = ifelse(region == "N", "AN", "TU"), age, lp = horvath_lp, CPE, ABSOLUTE, NL,
        aneuploidy, tmb, TP53, epiTOC2)]
}
gse_joint <- gse_all[region != "HDB", .(patient = patient_id, sample = sample_id, region, age, lp = horvath_lp)]
