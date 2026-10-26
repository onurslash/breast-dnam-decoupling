## One replicate of the parameter-recovery check: simulate, fit, keep the key quantities.
## Usage: Rscript demo/scripts/replicate.R <out.csv> <women> <seed>
source("demo/scripts/demo_lib.R")
a <- commandArgs(TRUE); s <- simulate_women(as.integer(a[2]), as.integer(a[3]))
fwrite(fit_women(s$data, s$truth)$table[quantity %in% names(KEY)][, seed := as.integer(a[3])], a[1])
