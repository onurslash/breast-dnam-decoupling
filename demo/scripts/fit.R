## Fit the joint model and compare with the true values; optional woman-level bootstrap.
## Usage: Rscript demo/scripts/fit.R <data.csv> <truth.csv> <estimates.csv> <bootstrap replicates> <seed>
source("demo/scripts/demo_lib.R")
a <- commandArgs(TRUE); B <- as.integer(a[4])
m <- fit_women(fread(a[1]), fread(a[2])); tab <- m$table
if (B > 0) {
  bt <- jm_boot(m$X, SPEC, m$fit, B = B, seed = as.integer(a[5]))
  bt <- melt(bt[, lapply(.SD, as.numeric), .SDcols = !"rep"], measure.vars = setdiff(names(bt), "rep"))
  tab <- merge(tab, bt[, .(boot_lo = quantile(value, .025, na.rm = TRUE), boot_hi = quantile(value, .975, na.rm = TRUE)),
                       by = .(quantity = as.character(variable))], by = "quantity", sort = FALSE)
}
fwrite(tab, a[3])
cat("convergence code", m$fit$conv, "| -logL", round(m$fit$nll, 2), "\n")
print(tab[quantity %in% names(KEY), .(quantity, truth = round(truth, 3), est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), covered)], row.names = FALSE)
