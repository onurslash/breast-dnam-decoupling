## Bias and coverage of the delta-method 95% intervals over the replicates.  Usage: Rscript demo/scripts/recovery.R <out.csv> <rep csv> ...
suppressMessages(library(data.table))
a <- commandArgs(TRUE); x <- rbindlist(lapply(a[-1], fread))
fwrite(x[, .(replicates = .N, truth = mean(truth), mean_est = mean(est), bias = mean(est - truth), emp_sd = sd(est),
             coverage = mean(covered)), by = quantity], a[1])
