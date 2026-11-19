## Checks of the model code (base R, no test framework). Run from the repository root:  Rscript tests/test_model.R
suppressMessages(library(data.table)); source("R/jm_model.R"); source("R/descriptive.R")
set.seed(1923L)
d     <- fread("example/example_data.csv")
truth <- with(fread("example/example_parameters.csv"), setNames(value, parameter))
ok    <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg, call. = FALSE); cat("ok  ", msg, "\n") }

## 1. The closed-form likelihood equals the multivariate normal density of each woman's samples:
##    y_i = mu_i + k_i u_i + e_i,  k_i = (1, ..., 1, rho_i),  Cov(y_i) = su2 k_i k_i' + diag(se2, ..., se2, s_i^2).
mvn_nll <- function(p, X, spec) {
  P <- as.list(p); v <- jm_var_u(P, spec); muB <- jm_mean_B(P, X); muT <- jm_mean_T(P, X, spec)
  rho <- jm_rho(P, X, spec); s2 <- jm_s2(P, X, spec)
  -sum(vapply(seq_len(X$n), function(i) {
    b <- which(X$B$id == i); t <- which(X$T$id == i)
    k <- c(rep(1, length(b)), rho[t]); S <- v[["su2"]] * tcrossprod(k) + diag(c(rep(v[["se2"]], length(b)), s2[t]), length(k))
    L <- chol(S); z <- backsolve(L, c(X$B$y[b], X$T$y[t]) - c(muB[b], muT[t]), transpose = TRUE)
    -0.5 * (length(k) * log(2 * pi) + 2 * sum(log(diag(L))) + sum(z^2))
  }, 0))
}
for (spec in list(list(purity = TRUE, rho = "const", disp = "pow", R = NA),
                  list(purity = TRUE, rho = "mix", disp = "mix", R = 0.5),
                  list(purity = FALSE, rho = "const", disp = "age", R = NA),
                  list(purity = TRUE, rho = "const", disp = "pow", R = NA, zvar = TRUE),
                  list(purity = TRUE, rho = "const", disp = "pow", R = NA, tme = TRUE),
                  list(purity = TRUE, rho = "const", disp = "pow", R = 0.5, tme = TRUE, lambda_tme = 0.5))) {
  X <- jm_prep(d, regions = c("CUB", "OQ"), purity = if (spec$purity) "purity", zt = "NL")
  p <- jm_start(X, spec); p <- p + rnorm(length(p), 0, 0.1)
  ok(abs(jm_nll(p, X, spec) - mvn_nll(p, X, spec)) < 1e-8,
     sprintf("closed-form likelihood = MVN density (rho %s, dispersion %s%s, R %s)", spec$rho, spec$disp,
             paste0(if (isTRUE(spec$zvar)) " + subtype" else "", if (isTRUE(spec$tme)) " + non-malignant line" else "",
                    if (!is.null(spec$lambda_tme)) " (fixed)" else ""), spec$R))
}

## 2. Shapley values: additive game returns its components; the four shares sum to one.
ok(isTRUE(all.equal(shapley(function(on) sum(c(1, 2, 3)[on]), 3), c(1, 2, 3))), "Shapley split of an additive game")
spec <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)
X  <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
dv <- jm_derived(truth, X, spec)
ok(abs(sum(dv[grep("^shapley_", names(dv))]) - 1) < 1e-12, "Shapley shares sum to one")
ok(abs(1 + sum(dv[grep("^bulk_from_", names(dv))]) - dv[["bulk_slope_ratio"]]) < 1e-12,
   "bulk slope ratio = 1 + slope + purity-age + covariate-age terms")
st <- modifyList(spec, list(tme = TRUE)); dt <- jm_derived(c(truth, c0 = 0.1, c1 = -0.05), X, st)
ok(abs(1 + sum(dt[grep("^bulk_from_", names(dt))]) - dt[["bulk_slope_ratio"]]) < 1e-12 &&
   abs(dt[["lambda_tme"]] - (1 - 0.05 / truth[["b"]])) < 1e-12, "same identity with a separate line for the non-malignant cells")

## 3. Parameter recovery in a large simulated data set (example design repeated 10 times; 2000 women).
big <- rbindlist(lapply(1:10, function(r) copy(d)[, patient := paste0(patient, "_", r)]))
Xb  <- jm_simulate(truth, jm_prep(big, regions = c("CUB", "OQ"), purity = "purity", zt = "NL"), spec)
fit <- jm_fit(Xb, spec); tb <- jm_table(fit, Xb, spec); tr <- jm_derived(truth, Xb, spec)
z   <- setNames((tb$est - tr[tb$quantity]) / tb$se, tb$quantity)
key <- c("b_years_per_decade", "lambda", "R", "rho", "kappa", "tumour_specific_sd_years")
print(data.table(quantity = key, truth = round(tr[key], 3), est = round(tb[match(key, quantity), est], 3), z = round(z[key], 2)), row.names = FALSE)
ok(fit$conv == 0 && all(abs(z[key]) < 3.5), "true values recovered (|z| < 3.5) from 2000 simulated women")

## 4. HC3 equals the sum of squared leave-one-out changes in the OLS coefficients.
Xr <- cbind(1, rnorm(40)); yr <- drop(Xr %*% c(1, 2)) + rnorm(40) * (1 + abs(Xr[, 2]))
loo <- t(vapply(1:40, function(i) lm.fit(Xr[-i, ], yr[-i])$coefficients - lm.fit(Xr, yr)$coefficients, numeric(2)))
ok(isTRUE(all.equal(hc3(Xr, yr)$se, unname(sqrt(colSums(loo^2))))), "HC3 = jackknife (leave-one-out) form")

## 5. Horvath inverse transformation: continuous at LP = 0 and inverse of the forward transformation.
F  <- function(age) ifelse(age <= 20, log(age + 1) - log(21), (age - 20) / 21)
ok(isTRUE(all.equal(horvath_years(F(c(0, 5, 20, 45, 90))), c(0, 5, 20, 45, 90))), "Horvath inverse transformation")
## 6. The tumour-only purity exponent (fit_cohort.R, null predictors) recovers kappa from simulated tumours.
n6 <- 4000; A6 <- rnorm(n6); p6 <- runif(n6, 0.2, 1); NL6 <- rbinom(n6, 1, 0.3)
y6 <- 1 + 0.3 * A6 + p6 * (0.5 - 0.2 * A6 - NL6) + rnorm(n6, sd = 0.4 * p6 * exp(0.1 * A6))
ok(abs(tumour_kappa(y6, A6, p6, NL6) - 1) < 0.1, "tumour-only purity exponent recovered (true kappa = 1)")
cat("all checks passed\n")
