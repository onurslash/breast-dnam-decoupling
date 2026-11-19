## Reproduce every table, figure and number of the paper from the shipped per-sample tables.
##   Rscript run_all.R            full run (about 45 min on one core)
##   QUICK=1 Rscript run_all.R    smoke test with few bootstrap and simulation replicates
suppressMessages(library(data.table))
source("R/config.R"); source("R/jm_model.R"); source("R/descriptive.R"); source("R/figures.R")
t0 <- Sys.time()
for (s in sort(list.files("analysis", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))) {
  message(format(Sys.time(), "%H:%M:%S"), "  ", s); source(s)
}
writeLines(capture.output(sessionInfo()), res("sessionInfo.txt"))
message("done in ", format(round(Sys.time() - t0, 1)), if (QUICK) " (QUICK mode: intervals are not the published ones)")
