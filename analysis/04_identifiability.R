## Identifiability: simulate from the fitted models with the real design and refit.
## Rule fixed in advance: lambda or rho not reported if |bias| > 0.10 or coverage < 0.90.
keep <- c("b_years_per_decade", "lambda", "lambda_bulk", "bulk_slope_ratio", "R", "rho", "kappa", "su_years", "se_years",
          "tumour_specific_sd_years", "sd_ratio", "sd_ratio_per_decade", "share_woman_level", "share_structured",
          "shapley_slope", "shapley_woman", "shapley_structured", "shapley_unexplained")
n_sim <- function(k) if (length(N_SIM) == 1) N_SIM else N_SIM[[k]]
sim_gse  <- jm_sim_study(X_gse, spec_gse, fit_gse$par, nsim = n_sim("GSE"), seed = SEED, keep = keep)
sim_tcga <- jm_sim_study(tcga_cpe$X, tcga_cpe$spec, tcga_cpe$fit$par, nsim = n_sim("TCGA"), seed = SEED, keep = keep)
sim_tcga <- sim_tcga[quantity != "R"]                       # R is fixed in TCGA-BRCA, not estimated
sims <- rbind(cbind(design = "GSE287331", sim_gse), cbind(design = "TCGA-BRCA", sim_tcga))
sims[, flag := quantity %in% c("lambda", "rho") & (abs(bias) > 0.10 | coverage < 0.90)]
fwrite(sims, res("identifiability.csv"))

## Misspecification: classical error in purity. Data are simulated from the fitted TCGA-BRCA (CPE) model with the
## observed purities as true values; the model is refitted after adding N(0, sd^2) error to purity (truncated to
## [0.05, 1]). sd 0.05 and 0.10 bracket the disagreement between CPE and ABSOLUTE (SD of difference 0.09).
purity_error <- function(m, sd_e, nsim, seed, keep = c("lambda", "kappa", "rho", "bulk_slope_ratio", "shapley_unexplained")) {
  truth <- jm_derived(m$fit$par, m$X, m$spec)[keep]; set.seed(seed)
  est <- rbindlist(lapply(seq_len(nsim), function(b) {
    Xs <- jm_simulate(m$fit$par, m$X, m$spec)
    Xs$T$p <- pmin(pmax(Xs$T$p + rnorm(length(Xs$T$p), 0, sd_e), 0.05), 1)
    f <- tryCatch(jm_fit(Xs, m$spec, start = m$fit$par, polish = FALSE, hessian = FALSE), error = function(e) NULL)
    if (is.null(f) || f$conv != 0) return(NULL)
    as.list(jm_derived(f$par, Xs, m$spec)[keep])
  }))
  data.table(sd_error = sd_e, quantity = keep, truth = unname(truth), mean_est = colMeans(est),
             bias = colMeans(est) - unname(truth), emp_sd = apply(est, 2, sd), n_ok = nrow(est))
}
fwrite(rbindlist(lapply(c(0.05, 0.10), function(e) purity_error(tcga_cpe, e, N_PE, SEED))), res("purity_error.csv"))
