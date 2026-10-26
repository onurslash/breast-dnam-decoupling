## Agreement of regenerated CSV files with the repository copies: identical bytes, or the same rows and columns
## with numeric differences below a relative tolerance (other platforms differ in the last digits of optimiser output).
## Usage: Rscript compare.R <new dir> <reference dir> <out csv> <expected-different files, comma separated> [tolerance]
suppressMessages(library(data.table))
a <- commandArgs(TRUE); tol <- if (length(a) > 4) as.numeric(a[5]) else 1e-4
expected <- strsplit(a[4], ",", fixed = TRUE)[[1]]
cmp <- function(f) {
  n <- file.path(a[1], f); r <- file.path(a[2], f)
  if (!file.exists(n)) return(data.table(file = f, status = "missing"))
  if (unname(tools::md5sum(n)) == unname(tools::md5sum(r))) return(data.table(file = f, status = "identical", rows = nrow(fread(r))))
  x <- fread(n); y <- fread(r)
  num <- names(y)[vapply(y, is.numeric, TRUE)]
  if (!identical(names(x), names(y)) || nrow(x) != nrow(y) || !all(vapply(x[, ..num], is.numeric, TRUE)))
    return(data.table(file = f, status = "different layout", rows = nrow(x)))
  key <- setdiff(names(y), num)
  if (length(key)) { setorderv(x, key); setorderv(y, key) }
  same_key <- all(vapply(key, function(k) identical(as.character(x[[k]]), as.character(y[[k]])), TRUE))
  d <- vapply(num, function(k) max(c(0, abs(x[[k]] - y[[k]])), na.rm = TRUE), 0)
  rel <- vapply(num, function(k) max(c(0, abs(x[[k]] - y[[k]]) / pmax(1, abs(y[[k]]))), na.rm = TRUE), 0)
  na_ok <- all(vapply(num, function(k) identical(is.na(x[[k]]), is.na(y[[k]])), TRUE))
  ok <- same_key && na_ok && max(rel) <= tol
  data.table(file = f, status = if (ok) "equal within tolerance" else "DIFFERENT", rows = nrow(x),
             max_abs_diff = signif(max(d), 3), max_rel_diff = signif(max(rel), 3))
}
res <- rbindlist(lapply(sort(list.files(a[2], pattern = "[.]csv$")), cmp), fill = TRUE)
res[file %in% expected & status != "identical", status := paste(status, "(expected: epithelial fraction recomputed)")]
fwrite(res, a[3]); print(res)
