## Simulated data set for the demo.  Usage: Rscript demo/scripts/simulate.R <data.csv> <truth.csv> <women> <seed>
source("demo/scripts/demo_lib.R")
a <- commandArgs(TRUE); s <- simulate_women(as.integer(a[3]), as.integer(a[4]))
fwrite(s$data, a[1]); fwrite(s$truth, a[2])
cat(sprintf("%d women, %d benign samples, %d tumours\n", uniqueN(s$data$patient), s$data[region != "TU", .N], s$data[region == "TU", .N]))
