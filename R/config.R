## Global settings. Every random step in the analysis is seeded from SEED.
SEED   <- 1923L
QUICK  <- identical(Sys.getenv("QUICK"), "1")          # QUICK=1 Rscript run_all.R : fast smoke test
B_BOOT <- if (QUICK) 50L  else 1000L                    # woman-level bootstrap, joint model
B_DESC <- if (QUICK) 50L  else 2000L                    # woman-level bootstrap, descriptive analysis
N_SIM  <- if (QUICK) 10L  else c(GSE = 500L, TCGA = 300L)
N_FLIP <- if (QUICK) 200L else 5000L                    # simulated data sets for the sign-change check
N_PE   <- if (QUICK) 10L  else 200L                     # simulated data sets per purity-error level
R_GSE  <- NULL                                          # reliability carried from GSE287331 to TCGA-BRCA (set in 02)
YR     <- 21                                            # Horvath: 1 LP unit = 21 years above age 20
OUT    <- if (QUICK) "results_quick" else "results"     # QUICK output never overwrites the reference results
res    <- function(...) file.path(OUT, ...)
dir.create(res("figures"), recursive = TRUE, showWarnings = FALSE)
