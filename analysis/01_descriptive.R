## Descriptive paired analysis: Table 1, Supplementary Table S1, preprocessing check, observed sign changes.
w_tcga <- paired_wide(tcga_all, "N")
w_gse  <- paired_wide(gse_all, "CUB")
tab1 <- rbind(cbind(cohort = "TCGA-BRCA", paired_table(w_tcga, B_DESC, SEED)),
              cbind(cohort = "GSE287331", paired_table(w_gse, B_DESC, SEED)))
fwrite(tab1, res("table1_descriptive.csv"))

## Bulk slopes in the larger TCGA-BRCA sample used by the joint model (644 tumours, 97 benign samples).
bulk <- tcga_joint("CPE")[, {
  f <- lm.fit(cbind(1, age), lp)
  .(n = .N, r = cor(lp, age), slope_years_per_decade = 10 * YR * f$coefficients[[2]], resid_sd_years = YR * sqrt(sum(f$residuals^2) / (.N - 2)))
}, by = region]
fwrite(bulk, res("tcga_bulk_slopes.csv"))

## Supplementary Table S1: residual SD ratio for six clocks (scores already on their own scale, k = 1).
s1 <- mclock[, {
  w <- paired_wide(.SD, "N", value = "score"); t <- paired_table(w, B_DESC, SEED, k = 1)[quantity == "sd_ratio"]
  .(n = nrow(w), sd_ratio = t$est, lo = t$boot_lo, hi = t$boot_hi)
}, by = .(cohort, clock)]
s1 <- merge(s1, mcover[, .(cohort, clock, n_cpg = n_required, filled = fraction_median)], by = c("cohort", "clock"))
fwrite(s1, res("tableS1_multiclock.csv"))

## Preprocessing: tumour - CUB level difference at age 55 under three pipelines (GSE287331).
pp <- prep[, {
  w <- paired_wide(.SD, "CUB"); .(n = nrow(w), level55_years = paired_stats(w)[["level55"]])
}, by = pipeline]
fwrite(pp, res("preprocessing_levels.csv"))

## Observed sign changes of tumour - benign when the reference changes from CUB to OQ.
w3 <- dcast(gse_all[region %in% c("TU", "CUB", "OQ")], patient_id + age ~ region, value.var = "horvath_lp")[complete.cases(TU, CUB, OQ)]
flip_obs <- data.table(n = nrow(w3), changed = sum(sign(w3$TU - w3$CUB) != sign(w3$TU - w3$OQ)))
flip_obs[, proportion := changed / n]
fwrite(flip_obs, res("signflip_observed.csv"))
