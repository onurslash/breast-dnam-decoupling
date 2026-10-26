## Horvath linear predictor (LP) of every GSE287331 sample from the clock-CpG beta table
## (beta values processed by the source study with SeSAMe; clock CpGs extracted from the GEO data in the earlier pilot).
## The 19 Horvath CpGs absent from the EPIC array enter with fixed gold-standard contributions; clock CpGs with missing
## values (whole rows or single cells) take the gold-standard beta.
## Usage: Rscript gse_lp.R <clock-CpG table> <GSE287331_meta.csv.gz> <reference_package_v2/data> <out.csv>
suppressMessages(library(data.table))
a <- commandArgs(TRUE); ref <- a[3]
B    <- fread(a[1]); setnames(B, 1, "cpg")
cf   <- fread(file.path(ref, "horvath_coefficients.csv"))
miss <- fread(file.path(ref, "horvath_EPIC_missing19_gold_locked.csv"))
gold <- fread(file.path(ref, "horvath_gold_standard.csv"))
H_INT <- 0.695507258                                                 # Horvath (2013) intercept
pres <- intersect(cf$cpg, B$cpg)
stopifnot(nrow(cf) == 353L, setequal(c(pres, miss$cpg), cf$cpg), !anyDuplicated(B$cpg))
M <- as.matrix(B[match(pres, cpg), -1]); na <- is.na(M)
M[na] <- gold$gold[match(pres, gold$CpG)][row(M)[na]]
lp <- H_INT + sum(miss$fixed_LP_contribution) + drop(crossprod(cf$coefficient[match(pres, cf$cpg)], M))
meta <- fread(text = readLines(gzfile(a[2]), encoding = "UTF-8"))      # no R.utils needed
setnames(meta, c("idat", "id", "region", "cc", "age", "race", "bmi", "ctype", "grade", "st", "er", "pgr", "her2"))
s <- merge(data.table(idat = colnames(M), lp = lp), meta[, .(idat, id, region, age)], by = "idat")
s[, patient := fifelse(region == "HDB", as.character(id), sub("^[A-Z]+-0*", "", id))]
stopifnot(nrow(s) == 446L, !anyNA(s$lp))
setorder(s, patient, idat)
fwrite(s[, .(sample_id = idat, patient_id = patient, region, age, horvath_lp = lp)], a[4])
cat("Horvath LP for", nrow(s), "samples;", sum(na), "missing beta values and", nrow(miss), "absent CpGs set to gold-standard values\n")
