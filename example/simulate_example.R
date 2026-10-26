## Writes the simulated example data (example/example_data.csv), the generating parameters
## (example/example_parameters.csv) and the true values of the derived quantities (example/example_truth.csv). Parameters are close to the TCGA-BRCA fit (CPE purity),
## with two benign regions per woman where available, so that R is estimated rather than fixed.
## Run from the repository root:  Rscript example/simulate_example.R
suppressMessages(library(data.table)); source("R/jm_model.R")
set.seed(1923L)
n  <- 200                                                   # 150 tumour + benign, 25 benign only, 25 tumour only
kind <- rep(c("both", "benign", "tumour"), c(150, 25, 25))
w  <- data.table(patient = sprintf("W%03d", seq_len(n)), age = round(runif(n, 30, 85)),
                 purity = round(runif(n, 0.30, 0.95), 2), NL = rbinom(n, 1, 0.25),
                 m = ifelse(kind == "tumour", 0L, sample(1:2, n, replace = TRUE)), tumour = kind != "benign")
d <- rbind(w[m >= 1, .(patient, region = "CUB", age)], w[m == 2, .(patient, region = "OQ", age)],
           w[tumour == TRUE, .(patient, region = "TU", age, purity, NL)], fill = TRUE)[order(patient, region)]
d[, lp := 0]
truth <- c(a = 2.175, b = 0.300, d1 = 0, g0 = 0.655, g1 = -0.134, z1 = -1.429,
           lsu = log(3.3 / YR), lse = log(3.3 / YR), rho = 1.5, lsT = 0.310, th = 0.064, kap = 1.8)
spec <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)
X  <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
Xs <- jm_simulate(truth, X, spec)
d[region != "TU", lp := round(Xs$B$y, 4)]; d[region == "TU", lp := round(Xs$T$y, 4)]   # jm_prep keeps row order
fwrite(d, "example/example_data.csv")
fwrite(data.table(parameter = names(truth), value = unname(truth)), "example/example_parameters.csv")
fwrite(data.table(quantity = names(jm_derived(truth, X, spec)), truth = unname(jm_derived(truth, X, spec))),
       "example/example_truth.csv")
cat(sprintf("%d women, %d benign samples, %d tumours\n", uniqueN(d$patient), d[region != "TU", .N], d[region == "TU", .N]))
