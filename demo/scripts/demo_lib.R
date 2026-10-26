## Simulation and fit used by the demo (sourced from the repository root).
suppressMessages(library(data.table)); source("R/jm_model.R")

## True parameters on the Horvath LP scale, close to the TCGA-BRCA fit (CPE purity): benign slope 6.3 years per decade,
## malignant slope ratio 0.55, woman-level and sample-level SD 3.3 years (R = 0.5), tumour loading 1.5, purity exponent 1.8.
TRUTH <- c(a = 2.175, b = 0.300, d1 = 0, g0 = 0.655, g1 = -0.134, z1 = -1.429, lsu = log(3.3 / YR), lse = log(3.3 / YR),
           rho = 1.5, lsT = 0.310, th = 0.064, kap = 1.8)
SPEC <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)     # R estimated: some women have two benign samples

## n women: 75% with a tumour and one or two benign samples (CUB, OQ), 12.5% benign only, 12.5% tumour only.
simulate_women <- function(n, seed) {
  set.seed(seed)
  kind <- sample(c("both", "benign", "tumour"), n, TRUE, c(.75, .125, .125))
  w <- data.table(patient = sprintf("W%04d", seq_len(n)), age = round(runif(n, 30, 85)), purity = round(runif(n, .30, .95), 2),
                  NL = rbinom(n, 1, .25), m = ifelse(kind == "tumour", 0L, sample(1:2, n, TRUE)), tumour = kind != "benign")
  d <- rbind(w[m >= 1, .(patient, region = "CUB", age)], w[m == 2, .(patient, region = "OQ", age)],
             w[tumour == TRUE, .(patient, region = "TU", age, purity, NL)], fill = TRUE)[order(patient, region)]
  X <- jm_prep(d[, lp := 0], regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
  Xs <- jm_simulate(TRUTH, X, SPEC)
  d[region != "TU", lp := round(Xs$B$y, 4)][region == "TU", lp := round(Xs$T$y, 4)]   # jm_prep keeps the row order
  list(data = d, truth = data.table(quantity = names(jm_derived(TRUTH, X, SPEC)), truth = unname(jm_derived(TRUTH, X, SPEC))))
}

fit_women <- function(d, truth) {
  X <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
  f <- jm_fit(X, SPEC)
  list(fit = f, X = X, table = merge(truth, jm_table(f, X, SPEC), by = "quantity", sort = FALSE)[, covered := lo <= truth & truth <= hi][])
}

KEY <- c(b_years_per_decade = "Benign slope (years per decade)", lambda = "Malignant slope ratio, lambda",
         R = "Reliability of one benign sample, R", rho = "Tumour loading on woman-level deviation, rho",
         kappa = "Purity exponent of dispersion, kappa", tumour_specific_sd_years = "Total tumour-specific SD (years)",
         shapley_unexplained = "Share of fall in r2: unexplained tumour-specific", shapley_slope = "Share of fall in r2: bulk age slope")
