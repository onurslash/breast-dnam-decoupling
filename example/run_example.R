## Fit the joint model to the simulated example data and compare with the true values (runs in seconds).
## Run from the repository root:  Rscript example/run_example.R
suppressMessages(library(data.table)); source("R/jm_model.R")
d    <- fread("example/example_data.csv")                  # patient, region (CUB/OQ benign, TU tumour), age, purity, NL, lp
spec <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)   # R = NA: estimated (needs women with >= 2 benign samples)
X    <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
fit  <- jm_fit(X, spec)
tab  <- merge(jm_table(fit, X, spec), fread("example/example_truth.csv"), by = "quantity", sort = FALSE)
show <- c("b_years_per_decade", "lambda", "R", "rho", "kappa", "su_years", "se_years", "tumour_specific_sd_years",
          "shapley_slope", "shapley_woman", "shapley_structured", "shapley_unexplained")
print(tab[quantity %in% show, .(quantity, truth = round(truth, 3), est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3))],
      row.names = FALSE)
cat("convergence code:", fit$conv, " -logL:", round(fit$nll, 2), "\n")
