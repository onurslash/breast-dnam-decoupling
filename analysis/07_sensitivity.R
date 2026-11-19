## Sensitivity and supplementary analyses, from the shipped per-sample tables. Uses R_GSE and R_boot (02) and the main
## TCGA-BRCA fits (03); run after them through run_all.R, or standalone (02 is then rerun).
if (!exists("R_boot")) { source("R/config.R"); source("R/jm_model.R"); source("R/descriptive.R"); source("analysis/00_data.R")
                         source("analysis/02_joint_gse.R") }
if (!exists("tcga_cpe")) { grid <- fread(res("tcga_joint_grid.csv"))
  tcga_cpe <- list(tab = fread(res("tcga_joint_main_CPE.csv"))); tcga_abs <- list(tab = fread(res("tcga_joint_main_ABSOLUTE.csv"))) }
rv_t <- fread("data/tcga_brca_sensitivity.csv", na.strings = c("", "NA")); rv_g <- fread("data/gse287331_sensitivity.csv", na.strings = c("", "NA"))
s_main <- list(purity = TRUE, rho = "const", disp = "pow", R = R_GSE)
key <- c("lambda", "kappa", "unexplained_sd_years", "tumour_specific_sd_years", "shapley_unexplained")
aic <- function(f) 2 * f$nll + 2 * length(f$par)
X_main <- function(d, pur) jm_prep(d, regions = "AN", purity = pur, zt = "NL")
## tcga_joint() on a table whose LP column is replaced by `lp` (tumours only; benign samples keep the paper's LP)
with_lp <- function(pur, col) { d <- tcga_joint(pur); tu <- d$region == "TU"
  d$lp[tu] <- rv_t[[col]][match(d$sample[tu], rv_t$sample_id)]; d[region == "AN" | is.finite(lp)] }

## 1. Non-malignant cells of the tumour off the benign line: (1 - p)(c0 + c1 A) added to the tumour mean.
tme <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) {
  X <- X_main(tcga_joint(pur), pur); s <- modifyList(s_main, list(tme = TRUE)); f0 <- jm_fit(X, s_main); f <- jm_fit(X, s)
  bt <- jm_boot(X, s, f, B = length(R_boot), seed = SEED + 1L, R = R_boot)
  tab <- merge(jm_table(f, X, s), setnames(boot_ci(bt), c("boot_lo", "boot_hi", "valid"), c("bootR_lo", "bootR_hi", "validR")), by = "quantity")
  cbind(purity = pur, AIC_main = aic(f0), AIC = aic(f), lrt_p = pchisq(2 * (f0$nll - f$nll), 2, lower.tail = FALSE),
        tab[quantity %in% c(key, "lambda_tme", "tme_offset55_years")])
}))
fwrite(tme, res("sens_tme.csv"))
tme_grid <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) { X <- X_main(tcga_joint(pur), pur)
  rbindlist(lapply(c(0, 0.25, 0.5, 0.75, 1, 1.25), function(lt) { s <- modifyList(s_main, list(tme = TRUE, lambda_tme = lt)); f <- jm_fit(X, s)
    cbind(purity = pur, lambda_tme = lt, AIC = aic(f), jm_table(f, X, s)[quantity %in% c(key, "tme_offset55_years")]) })) }))
fwrite(tme_grid, res("sens_tme_grid.csv"))

## 2. High-purity tumours: the non-malignant fraction is at most 1 - threshold.
hp <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) rbindlist(lapply(c(0, 0.6, 0.7, 0.8), function(thr) {
  X <- X_main(tcga_joint(pur)[region == "AN" | get(pur) >= thr], pur); f <- jm_fit(X, s_main)
  sb <- list(purity = FALSE, rho = "const", disp = "age", R = R_GSE); fb <- jm_fit(X, sb)
  cbind(purity = pur, threshold = thr, tumours = length(X$T$y), mean_purity = mean(X$T$p),
        rbind(jm_table(f, X, s_main)[quantity %in% key], jm_table(fb, X, sb)[quantity == "lambda_bulk"]))
}))))
fwrite(hp, res("sens_high_purity.csv"))

## 3. Shapley shares across the 40 specifications of the grid (03).
sg <- dcast(grid[grepl("^shapley_|^kappa$|^lambda$", quantity)], purity + subtype_term + disp + R + AIC ~ quantity, value.var = "est")
fwrite(sg, res("sens_shapley_grid.csv"))
sh <- grep("^shapley_", names(sg), value = TRUE)
fwrite(rbind(cbind(set = "all 40", melt(sg, measure.vars = sh)[, .(min = min(value), max = max(value)), by = variable]),
             cbind(set = "purity-scaled dispersion (20)", melt(sg[disp == "pow"], measure.vars = sh)[, .(min = min(value), max = max(value)), by = variable]))[,
  largest_in := c(tabulate(max.col(as.matrix(sg[, sh, with = FALSE]), "first"), length(sh)), tabulate(max.col(as.matrix(sg[disp == "pow", sh, with = FALSE]), "first"), length(sh)))],
  res("sens_shapley_ranges.csv"))

## 4. Null linear predictors: 200 sets each of random, mean-SD-matched and age-association-matched non-clock CpGs
## with the Horvath weights (workflow/scripts/null_lp.py). Same statistics as for the clock; the tumour-only purity
## exponent comes from a heteroscedastic regression with mean (1, A, p, pA, p NL) and log variance 2 kappa log p + 2 theta A.
nl <- merge(tcga_all, fread("data/tcga_null_lp.csv.gz"), by = "sample_id")
lps <- c("horvath_lp", grep("^(RANDOM|MATCHED|AGEMATCHED)_", names(nl), value = TRUE))
NN <- nl[region == "N"]; TT <- nl[region == "TU" & is.finite(NL)]
tC <- TT[is.finite(CPE) & CPE > 0 & CPE <= 1]; tA <- TT[is.finite(ABSOLUTE) & ABSOLUTE > 0 & ABSOLUTE <= 1]
rsd <- function(y, a) sqrt(sum(lm.fit(cbind(1, a), y)$residuals^2) / (length(y) - 2))
null_stats <- rbindlist(lapply(lps, function(v) data.table(lp = v,
  r_benign = cor(NN[[v]], NN$age), sd_benign_resid = rsd(NN[[v]], NN$age), sd_tumour_resid = rsd(tC[[v]], tC$age),
  sd_ratio_paired = paired_stats(paired_wide(nl, "N", value = v))[["sd_ratio"]],
  kappa_CPE = tumour_kappa(tC[[v]], (tC$age - 55) / 10, tC$CPE, tC$NL), kappa_ABSOLUTE = tumour_kappa(tA[[v]], (tA$age - 55) / 10, tA$ABSOLUTE, tA$NL))))
null_stats[, family := fifelse(lp == "horvath_lp", "Horvath", sub("_[0-9]+$", "", lp))]
fwrite(null_stats, res("sens_null_lp.csv"))
h <- null_stats[family == "Horvath"]; st <- setdiff(names(null_stats), c("lp", "family"))
fwrite(melt(null_stats[family != "Horvath"], id.vars = c("lp", "family"))[, .(median = median(value), q025 = quantile(value, .025),
  q975 = quantile(value, .975), horvath = h[[as.character(variable[1])]], prop_null_ge_horvath = mean(value >= h[[as.character(variable[1])]])),
  by = .(family, statistic = variable)], res("sens_null_summary.csv"))

## 5. Copy number at the clock CpGs: main fits with the CN-adjusted tumour LP (linear and quadratic in local CN).
cn <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) rbindlist(lapply(c("horvath_lp", "lp_cn_linear", "lp_cn_quadratic"), function(v) {
  d <- if (v == "horvath_lp") tcga_joint(pur)[region == "AN" | sample %in% rv_t[is.finite(lp_cn_linear), sample_id]] else with_lp(pur, v)
  X <- X_main(d, pur); f <- jm_fit(X, s_main); cbind(purity = pur, lp = v, tumours = length(X$T$y), jm_table(f, X, s_main)[quantity %in% key])
}))))
tu <- merge(tcga_all[region == "TU", .(sample_id, horvath_lp)], rv_t[is.finite(lp_cn_linear), .(sample_id, lp_cn_linear, lp_cn_quadratic)], by = "sample_id")
fwrite(cn, res("sens_copy_number.csv"))
fwrite(tu[, .(tumours = .N, cn_component_sd_years = YR * c(sd(horvath_lp - lp_cn_linear), sd(horvath_lp - lp_cn_quadratic)),
              share_of_tumour_lp_variance = c(var(horvath_lp - lp_cn_linear), var(horvath_lp - lp_cn_quadratic)) / var(horvath_lp),
              model = c("linear", "quadratic"))], res("sens_copy_number_component.csv"))

## 6. Missing values: sporadic gaps filled with the median of the same CpG and tissue in the same cohort.
fill_n <- rbind(rv_t[, .(cohort = "TCGA-BRCA", samples = .N, with_gap = sum(n_filled_sporadic > 0), cells = sum(n_filled_sporadic),
                         median = median(n_filled_sporadic), max = max(n_filled_sporadic))],
                rv_g[, .(cohort = "GSE287331", samples = .N, with_gap = sum(n_filled_sporadic > 0), cells = sum(n_filled_sporadic),
                         median = median(n_filled_sporadic), max = max(n_filled_sporadic))])
gl <- copy(gse_joint)[, lp := rv_g$lp_alt_fill[match(sample, rv_g$sample_id)]]; Xg <- jm_prep(gl, regions = c("CUB", "OQ", "AN"))
ga <- copy(gse_all)[, horvath_lp := rv_g$lp_alt_fill[match(sample_id, rv_g$sample_id)]]
fill <- rbind(rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) { X <- X_main(with_lp(pur, "lp_alt_fill"), pur); f <- jm_fit(X, s_main)
                cbind(cohort = "TCGA-BRCA", analysis = pur, jm_table(f, X, s_main)[quantity %in% key]) })),
              cbind(cohort = "GSE287331", analysis = "joint", jm_table(jm_fit(Xg, spec_gse), Xg, spec_gse)[quantity %in% c("R", "su_years", "se_years", "b_years_per_decade", "tumour_specific_sd_years")]),
              cbind(cohort = "GSE287331", analysis = "paired CUB", data.table(quantity = c("sd_ratio", "level55"), est = paired_stats(paired_wide(ga, "CUB"))[c("sd_ratio", "level55")])),
              fill = TRUE)
fwrite(fill_n, res("sens_fill_counts.csv")); fwrite(fill, res("sens_fill_sensitivity.csv"))

## 7. Level difference at age 55 between cohorts: benign region, clock CpGs missing on either platform, ER status.
er_t <- rv_t[, .(sample_id, er)]; er_g <- rv_g[, .(sample_id, er)]
lev <- function(w) { if (nrow(w) < 10) return(data.table(n = nrow(w)))
  h3 <- hc3(cbind(1, w$age - 55), w$TU - w$N); q <- qt(.975, nrow(w) - 2)
  data.table(n = nrow(w), level55 = YR * h3$coef[1], lo = YR * (h3$coef[1] - q * h3$se[1]), hi = YR * (h3$coef[1] + q * h3$se[1])) }
pw <- function(d, ref, v, ers) { w <- paired_wide(d, ref, value = v); tu_er <- ers[match(d[region == "TU"]$sample_id, ers$sample_id), er]
  merge(w, data.table(patient_id = d[region == "TU"]$patient_id, er = tu_er), by = "patient_id", all.x = TRUE) }
lt <- copy(tcga_all)[, lp_harmonised := rv_t$lp_harmonised[match(sample_id, rv_t$sample_id)]]
lg <- copy(gse_all)[, lp_harmonised := rv_g$lp_harmonised[match(sample_id, rv_g$sample_id)]]
cells <- CJ(lp = c("horvath_lp", "lp_harmonised"), ref = c("N", "CUB", "OQ", "AN"), er = c("all", "positive", "negative"), sorted = FALSE)
levels55 <- rbindlist(lapply(seq_len(nrow(cells)), function(i) {
  v <- cells$lp[i]; r <- cells$ref[i]; e <- cells$er[i]
  w <- if (r == "N") pw(lt, "N", v, er_t) else pw(lg, r, v, er_g)
  if (e != "all") w <- w[w$er %in% e]
  cbind(cohort = if (r == "N") "TCGA-BRCA" else "GSE287331", reference = if (r == "N") "AN" else r, lp = v, er = e, lev(w))
}), fill = TRUE)
fwrite(levels55, res("sens_level55.csv"))
gap <- rbindlist(lapply(c("horvath_lp", "lp_harmonised"), function(v) {
  D <- rbind(pw(lt, "N", v, er_t)[, .(cohort = "TCGA-BRCA", er, age, d = YR * (TU - N))], pw(lg, "CUB", v, er_g)[, .(cohort = "GSE287331", er, age, d = YR * (TU - N))])
  ## all pairs; pairs with known ER status; the latter adjusted for ER (cohort-specific age slopes throughout)
  rbindlist(lapply(c("all", "er_known", "er_adjusted"), function(m) { Dk <- if (m == "all") D else D[!is.na(er)]
    X <- cbind(1, Dk$cohort == "TCGA-BRCA", Dk$age - 55, (Dk$age - 55) * (Dk$cohort == "TCGA-BRCA"))
    if (m == "er_adjusted") X <- cbind(X, Dk$er == "negative"); h3 <- hc3(X, Dk$d); q <- qt(.975, nrow(Dk) - ncol(X))
    data.table(lp = v, sample = m, n = nrow(Dk), tcga_minus_gse = h3$coef[2], lo = h3$coef[2] - q * h3$se[2], hi = h3$coef[2] + q * h3$se[2],
               er_negative = if (m == "er_adjusted") h3$coef[5] else NA_real_) }))
}))
er_share <- rbind(pw(lt, "N", "horvath_lp", er_t)[, .(cohort = "TCGA-BRCA", n = .N, er_negative = sum(er == "negative", na.rm = TRUE), er_known = sum(!is.na(er)))],
                  pw(lg, "CUB", "horvath_lp", er_g)[, .(cohort = "GSE287331", n = .N, er_negative = sum(er == "negative", na.rm = TRUE), er_known = sum(!is.na(er)))])
fwrite(gap, res("sens_level55_gap.csv")); fwrite(er_share, res("sens_er_composition.csv"))

## 8. Independent proliferation measure: PAM50 proliferation genes (RNA) and MKI67 against epiTOC2.
z <- function(x) (x - mean(x)) / sd(x)
gp <- tcga_joint("CPE")[, c("epiTOC2_no_overlap", "rna_prolif", "mki67_log2") := rv_t[match(sample, rv_t$sample_id), .(epiTOC2_no_overlap, rna_prolif, mki67_log2)]]   # row order as in 03
gp <- gp[region == "AN" | (is.finite(aneuploidy) & is.finite(tmb) & is.finite(TP53) & is.finite(epiTOC2) & is.finite(rna_prolif))]
gp[region == "TU", `:=`(aneu10 = aneuploidy / 10, ltmb = log1p(tmb), ep = z(epiTOC2), epn = z(epiTOC2_no_overlap), rp = z(rna_prolif), mk = z(mki67_log2))]
G <- c("NL", "aneu10", "ltmb", "TP53")
pm <- list(base = "NL", genomic = G, genomic_epiTOC2 = c(G, "ep"), genomic_epiTOC2_no_shared_CpG = c(G, "epn"), genomic_RNA_proliferation = c(G, "rp"),
           genomic_MKI67 = c(G, "mk"), genomic_RNA_proliferation_epiTOC2 = c(G, "rp", "ep"))
pf <- lapply(pm, function(zt) { X <- jm_prep(gp, regions = "AN", purity = "CPE", zt = zt); list(X = X, fit = jm_fit(X, s_main), zt = zt) })
pb <- lapply(pf[1:5], function(m) jm_boot(m$X, s_main, m$fit, B = B_BOOT, seed = SEED + 2L))
uvar <- function(m) jm_derived(m$fit$par, m$X, s_main)[["unexplained_sd_years"]]^2
prolif <- rbindlist(lapply(names(pf), function(k) { m <- pf[[k]]; zk <- paste0("z", length(m$zt))
  r <- if (k %in% names(pb)[-1]) { b <- merge(pb$base[, .(rep, v0 = unexplained_sd_years^2)], pb[[k]][, .(rep, v1 = unexplained_sd_years^2)], by = "rep"); 1 - b$v1 / b$v0 } else NA_real_
  data.table(model = k, tumours = length(m$X$T$y), AIC = aic(m$fit), reduction = 1 - uvar(m) / uvar(pf$base), lo = quantile(r, .025, na.rm = TRUE), hi = quantile(r, .975, na.rm = TRUE),
             last_term = m$zt[length(m$zt)], years_per_unit = YR * m$fit$par[[zk]], se = YR * sqrt(m$fit$V[zk, zk]),
             lrt_p_vs_genomic = if (k %in% c("base", "genomic")) NA_real_ else pchisq(2 * (pf$genomic$fit$nll - m$fit$nll), length(m$zt) - 4, lower.tail = FALSE),
             dcast(jm_table(m$fit, m$X, s_main)[quantity %in% c("kappa", "lambda", "shapley_unexplained")], . ~ quantity, value.var = c("est", "lo", "hi"))[, -1]) }))
fwrite(prolif, res("sens_proliferation.csv"))
fwrite(as.data.table(cor(gp[region == "TU", .(epiTOC2 = ep, epiTOC2_no_shared_CpG = epn, RNA_proliferation = rp, MKI67 = mk, aneuploidy = aneu10, log_TMB = ltmb, TP53, non_luminal = NL, CPE, age)]),
       keep.rownames = "variable"), res("sens_proliferation_correlations.csv"))

## 9. Parameter table: main estimates with bootstrap intervals (R drawn from GSE287331 in TCGA-BRCA).
pq <- c("b_years_per_decade", "lambda", "kappa", "rho", "R", "su_years", "se_years", "sd_full_purity_years", "structured_sd_years", "unexplained_sd_years", "sd_ratio_per_decade")
fwrite(rbind(tcga_cpe$tab[quantity %in% pq, .(cohort = "TCGA-BRCA, CPE", quantity, est, lo = bootR_lo, hi = bootR_hi)],
             tcga_abs$tab[quantity %in% pq, .(cohort = "TCGA-BRCA, ABSOLUTE", quantity, est, lo = bootR_lo, hi = bootR_hi)],
             gse_main[quantity %in% pq, .(cohort = "GSE287331", quantity, est, lo = boot_lo, hi = boot_hi)]), res("sens_parameters.csv"))

## 10. Tumours left out of the joint model for lack of a luminal/non-luminal label (PAM50 Normal-like or missing).
fwrite(rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) tcga_all[region == "TU" & is.finite(get(pur)) & get(pur) > 0 & get(pur) <= 1,
  .(purity = pur, with_purity = .N, used = sum(is.finite(NL)), normal_like = sum(pam50 == "Normal"), no_pam50 = sum(pam50 == "" | is.na(pam50)))])),
  res("sens_sample_flow.csv"))

## Figures (English): model schematic (Figure 1), null predictors (Figure S2), non-malignant cells (Figure S3).
if (!exists("TEAL")) source("R/figures.R")
source("R/figures_sensitivity.R")
figR_schematic(res("figures/en_fig_model.png"))
figR_null(null_stats, res("figures/en_figS_null.png"))
figR_tme(tme_grid, tme[quantity %in% c("lambda", "kappa", "lambda_tme")], res("figures/en_figS_tme.png"))
