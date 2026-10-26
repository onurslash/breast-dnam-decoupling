## TCGA-BRCA: specification grid, the two main fits (CPE and ABSOLUTE purity) with cluster bootstrap,
## subtype-dependent variance, and the two-stage estimator of the earlier analysis.
grid <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) {
  d <- tcga_joint(pur)
  rbindlist(lapply(list(NULL, "NL"), function(zt) rbindlist(lapply(c(R_LO, R_GSE, 0.7, 0.9, 0.99), function(R)
    rbindlist(lapply(c("age", "pow"), function(ds) {
      X <- jm_prep(d, regions = "AN", purity = pur, zt = zt); s <- list(purity = TRUE, rho = "const", disp = ds, R = R)
      f <- jm_fit(X, s)
      cbind(purity = pur, subtype_term = !is.null(zt), R = R, disp = ds, AIC = 2 * f$nll + 2 * length(f$par), conv = f$conv,
            women = X$n, tumours = length(X$T$y), normals = length(X$B$y), paired = sum(X$B$id %in% X$T$id), jm_table(f, X, s))
    }))))))
}))
fwrite(grid, res("tcga_joint_grid.csv"))

## Main fits. boot_*: woman-level bootstrap with R fixed at the GSE287331 estimate.
## bootR_*: the same with R drawn from the GSE287331 bootstrap (one draw per replicate; independent random stream),
## so that the intervals carry the uncertainty of the transferred reliability.
main_fit <- function(pur) {
  X <- jm_prep(tcga_joint(pur), regions = "AN", purity = pur, zt = "NL")
  s <- list(purity = TRUE, rho = "const", disp = "pow", R = R_GSE)
  f <- jm_fit(X, s)
  bt  <- jm_boot(X, s, f, B = B_BOOT, seed = SEED)
  btR <- jm_boot(X, s, f, B = length(R_boot), seed = SEED + 1L, R = R_boot)
  ciR <- setnames(boot_ci(btR), c("boot_lo", "boot_hi", "valid"), c("bootR_lo", "bootR_hi", "validR"))
  tab <- Reduce(function(a, b) merge(a, b, by = "quantity", sort = FALSE), list(jm_table(f, X, s), boot_ci(bt), ciR))
  fwrite(tab, res(sprintf("tcga_joint_main_%s.csv", pur)))
  saveRDS(list(fit = f, X = X, spec = s), res(sprintf("tcga_main_fit_%s.rds", pur)))
  list(fit = f, X = X, spec = s, tab = tab)
}
tcga_cpe <- main_fit("CPE")
tcga_abs <- main_fit("ABSOLUTE")

## Subtype in the variance: does the purity exponent survive when non-luminal tumours may have their own dispersion?
mains <- list(CPE = tcga_cpe, ABSOLUTE = tcga_abs)
zvar <- rbindlist(lapply(names(mains), function(pur) {
  m <- mains[[pur]]; s <- modifyList(m$spec, list(zvar = TRUE)); f <- jm_fit(m$X, s)
  cbind(purity = pur, AIC_main = 2 * m$fit$nll + 2 * length(m$fit$par), AIC = 2 * f$nll + 2 * length(f$par), conv = f$conv,
        jm_table(f, m$X, s))
}))
fwrite(zvar, res("tcga_subtype_variance.csv"))

## Same tumours: CPE and ABSOLUTE fitted to the tumours that have both purity estimates (method vs sample).
both <- tcga_all[region == "TU" & is.finite(NL) & is.finite(CPE) & CPE > 0 & CPE <= 1 & is.finite(ABSOLUTE) & ABSOLUTE > 0 & ABSOLUTE <= 1, patient_id]
same <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) {
  X <- jm_prep(tcga_joint(pur)[region == "AN" | patient %in% both], regions = "AN", purity = pur, zt = "NL")
  s <- list(purity = TRUE, rho = "const", disp = "pow", R = R_GSE); f <- jm_fit(X, s)
  cbind(purity = pur, tumours = length(X$T$y), AIC = 2 * f$nll + 2 * length(f$par), conv = f$conv, jm_table(f, X, s))
}))
fwrite(same, res("tcga_same_tumours.csv"))

## What does the tumour-specific dispersion track? Tumour covariates added to the malignant (purity-weighted) mean,
## complete cases (CPE). Genomic, methylation-independent: aneuploidy (per 10 arms), log(1 + TMB), TP53 mutation.
## Methylation-derived: epiTOC2 mitotic score (per SD); it rises with age, so lambda is not interpreted in that model.
gc <- tcga_joint("CPE")[region == "AN" | (is.finite(aneuploidy) & is.finite(tmb) & is.finite(TP53) & is.finite(epiTOC2))]
gc[region == "TU", `:=`(aneu10 = aneuploidy / 10, ltmb = log1p(tmb), ep = (epiTOC2 - mean(epiTOC2)) / sd(epiTOC2))]
cov_models <- list(base = "NL", genomic = c("NL", "aneu10", "ltmb", "TP53"), genomic_mitotic = c("NL", "aneu10", "ltmb", "TP53", "ep"))
s_cov <- list(purity = TRUE, rho = "const", disp = "pow", R = R_GSE)
cov_fits <- lapply(cov_models, function(zt) { X <- jm_prep(gc, regions = "AN", purity = "CPE", zt = zt); list(X = X, fit = jm_fit(X, s_cov), zt = zt) })
fwrite(rbindlist(lapply(names(cov_fits), function(k) { m <- cov_fits[[k]]
  cbind(model = k, tumours = length(m$X$T$y), AIC = 2 * m$fit$nll + 2 * length(m$fit$par), conv = m$fit$conv, jm_table(m$fit, m$X, s_cov)) })),
  res("tcga_covariate_models.csv"))
fwrite(rbindlist(lapply(names(cov_fits)[-1], function(k) { m <- cov_fits[[k]]; z <- paste0("z", seq_along(m$zt))
  data.table(model = k, term = m$zt, years_full_purity = YR * m$fit$par[z], se = YR * sqrt(diag(m$fit$V)[z]))[,
    `:=`(lo = years_full_purity - 1.96 * se, hi = years_full_purity + 1.96 * se)] })), res("tcga_covariate_effects.csv"))
## Paired bootstrap (identical resamples for the three models): reduction of the unexplained tumour variance.
cov_boot <- lapply(cov_fits, function(m) jm_boot(m$X, s_cov, m$fit, B = B_BOOT, seed = SEED + 2L))
red <- function(k) {
  b <- merge(cov_boot$base[, .(rep, v0 = unexplained_sd_years^2)], cov_boot[[k]][, .(rep, v1 = unexplained_sd_years^2)], by = "rep")
  e0 <- jm_derived(cov_fits$base$fit$par, cov_fits$base$X, s_cov)[["unexplained_sd_years"]]^2
  e1 <- jm_derived(cov_fits[[k]]$fit$par, cov_fits[[k]]$X, s_cov)[["unexplained_sd_years"]]^2
  r <- 1 - b$v1 / b$v0
  data.table(model = k, reduction = 1 - e1 / e0, lo = quantile(r, .025), hi = quantile(r, .975), valid = nrow(b),
             lrt_p = pchisq(2 * (cov_fits$base$fit$nll - cov_fits[[k]]$fit$nll), length(cov_fits[[k]]$zt) - 1, lower.tail = FALSE))
}
fwrite(rbind(red("genomic"), red("genomic_mitotic")), res("tcga_covariate_reduction.csv"))

## Two-stage estimator used in the earlier analysis: benign OLS line, then purity-weighted tumour deviations.
two_stage <- function(pur, B, seed) {
  ns <- tcga_all[region == "N"]; ts <- tcga_all[region == "TU" & is.finite(NL) & is.finite(get(pur)) & get(pur) > 0 & get(pur) <= 1]
  ids <- sort(unique(c(ns$patient_id, ts$patient_id))); ni <- match(ns$patient_id, ids); ti <- match(ts$patient_id, ids)
  XN <- cbind(1, ns$age - 55); XB <- cbind(1, ts$age - 55); p <- ts[[pur]]
  XM <- cbind(p, p * (ts$age - 55), p * ts$NL)
  est <- function(m) {
    nf <- lm.wfit(XN, ns$horvath_lp, m[ni]); g <- lm.wfit(XM, ts$horvath_lp - drop(XB %*% nf$coefficients), m[ti])$coefficients
    1 + g[[2]] / nf$coefficients[[2]]
  }
  set.seed(seed)
  bt <- replicate(B, est(tabulate(sample.int(length(ids), length(ids), replace = TRUE), nbins = length(ids))))
  data.table(purity = pur, lambda = est(rep(1, length(ids))), lo = quantile(bt, .025), hi = quantile(bt, .975))
}
fwrite(rbind(two_stage("CPE", B_DESC, SEED), two_stage("ABSOLUTE", B_DESC, SEED)), res("tcga_two_stage_lambda.csv"))
