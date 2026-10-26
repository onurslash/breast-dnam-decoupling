## Model checks: CUB-OQ residual agreement, predicted sign changes, dispersion by purity fifths.
P <- as.list(fit_gse$par); v <- jm_var_u(P, spec_gse)
w <- dcast(gse_joint[region %in% c("TU", "CUB", "OQ")], patient + age ~ region, value.var = "lp")
A <- (w$age - 55) / 10
res_cub <- YR * (w$CUB - (P$a + P$b * A)); res_oq <- YR * (w$OQ - (P$a + P$b * A + P$d1))
ok <- is.finite(res_cub) & is.finite(res_oq)
benign_res <- data.table(patient = w$patient[ok], cub = res_cub[ok], oq = res_oq[ok])
fwrite(benign_res, res("gse_benign_residuals.csv"))

wf <- w[complete.cases(TU, CUB, OQ)]; Af <- (wf$age - 55) / 10
set.seed(SEED)
flips <- replicate(N_FLIP, {
  u   <- rnorm(nrow(wf), 0, sqrt(v[["su2"]]))
  cub <- P$a + P$b * Af + u + rnorm(nrow(wf), 0, sqrt(v[["se2"]]))
  oq  <- P$a + P$b * Af + P$d1 + u + rnorm(nrow(wf), 0, sqrt(v[["se2"]]))
  tu  <- P$a + P$b * Af + P$t0 + P$t1 * Af + P$rho * u + rnorm(nrow(wf), 0, exp(P$lsT + P$th * Af))
  mean(sign(tu - cub) != sign(tu - oq))
})
fwrite(data.table(sim = seq_along(flips), proportion = flips), res("signflip_simulated.csv"))
fwrite(data.table(r_cub_oq = cor(benign_res$cub, benign_res$oq), n = nrow(benign_res), observed = flip_obs$proportion,
                  predicted_mean = mean(flips), predicted_lo = quantile(flips, .025), predicted_hi = quantile(flips, .975)),
       res("signflip_model.csv"))

## SD of the age- and subtype-adjusted tumour residual within purity fifths, and the model-implied SD curve.
disp <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) {
  t <- tcga_all[region == "TU" & is.finite(NL) & is.finite(get(pur)) & get(pur) > 0 & get(pur) <= 1]
  t[, r := YR * resid(lm(horvath_lp ~ age + NL))]
  t[, q := cut(get(pur), quantile(get(pur), 0:5 / 5), include.lowest = TRUE, labels = FALSE)]
  set.seed(SEED)
  t[, {
    ci <- quantile(replicate(2000, sd(sample(r, replace = TRUE))), c(.025, .975))
    .(purity = pur, median_purity = median(get(pur)), n = .N, sd = sd(r), lo = ci[[1]], hi = ci[[2]])
  }, by = q][order(q)]
}))
fwrite(disp, res("dispersion_by_purity.csv"))
curves <- rbindlist(lapply(c("CPE", "ABSOLUTE"), function(pur) {
  m <- if (pur == "CPE") tcga_cpe else tcga_abs; Q <- as.list(m$fit$par); vv <- jm_var_u(Q, m$spec)
  pg <- seq(min(m$X$T$p), 1, length.out = 200)
  data.table(purity = pur, p = pg, sd_years = YR * sqrt(Q$rho^2 * vv[["su2"]] + exp(2 * Q$lsT) * pg^(2 * Q$kap)), kappa = Q$kap)
}))
fwrite(curves, res("dispersion_model_curves.csv"))
fwrite(data.table(benign_resid_sd_years = bulk[region == "AN", resid_sd_years]), res("benign_resid_sd.csv"))

## Standardised conditional residuals of the main CPE fit, and a refit without tumours with |z| > 3.
zres <- data.table(z = jm_resid(tcga_cpe$fit, tcga_cpe$X, tcga_cpe$spec)$tumour, purity = tcga_cpe$X$T$p, age = 55 + 10 * tcga_cpe$X$T$A)
fwrite(zres, res("tcga_standardized_residuals.csv"))
keep <- abs(zres$z) <= 3; Xr <- tcga_cpe$X
Xr$T <- lapply(Xr$T, function(e) if (is.matrix(e)) e[keep, , drop = FALSE] else e[keep])
fwrite(cbind(excluded = sum(!keep), jm_table(jm_fit(Xr, tcga_cpe$spec), Xr, tcga_cpe$spec)), res("tcga_influence.csv"))
