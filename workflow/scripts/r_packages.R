## Check the R packages before the long stages start; they must already be present, as in the original upstream runs.
## Usage: Rscript r_packages.R <run library> <out csv>
a <- commandArgs(TRUE); lib <- a[1]; dir.create(lib, FALSE, TRUE)
need <- c("data.table", "R.utils", "nlme", "minfi", "wateRmelon", "RPMM", "IlluminaHumanMethylationEPICmanifest",
          "IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
v <- vapply(need, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_, "")
write.csv(data.frame(package = c("R", need), version = c(paste(R.version$major, R.version$minor, sep = "."), v)), a[2], row.names = FALSE)
if (anyNA(v)) stop("missing R packages: ", paste(need[is.na(v)], collapse = ", "))
cat("R packages ok:", paste(need, v, collapse = "; "), "\n")
