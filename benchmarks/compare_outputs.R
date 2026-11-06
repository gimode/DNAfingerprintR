# ==============================================================================
# Title:       Compare outputs
# Author:      Davis Gimode
# Description: This script compares two pipeline output folders, CSV by CSV.
# ==============================================================================
#
#   Rscript benchmarks/compare_outputs.R <baseline_dir> <new_dir> [tolerance]
#
# Every CSV found under both folders (matched by relative path) is compared
# cell by cell. Numbers are equal when they differ by no more than the
# tolerance (default 1e-9); everything else must match exactly. Rows are
# compared in file order, so a reordering counts as a difference.
#
# Files listed in IGNORE carry run dates or other values expected to change
# between runs and are skipped.
#
# Exit status is 0 when everything matches and 1 otherwise, so the script can
# gate a commit or a CI job.

IGNORE <- c("Variety_Assignment_RunConstants.csv", "truth_score_summary.csv")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript benchmarks/compare_outputs.R <baseline_dir> <new_dir> [tolerance]")
}
base_dir <- args[1]
new_dir  <- args[2]
tol      <- if (length(args) >= 3) as.numeric(args[3]) else 1e-9

list_csv <- function(d) {
  f <- list.files(d, pattern = "\\.csv$", recursive = TRUE)
  f[!basename(f) %in% IGNORE]
}

read_plain <- function(path) {
  utils::read.csv(path, colClasses = "character", check.names = FALSE,
                  na.strings = c("NA", ""), stringsAsFactors = FALSE)
}

compare_one <- function(a, b) {
  if (!identical(dim(a), dim(b))) {
    return(sprintf("dimensions differ: %s vs %s",
                   paste(dim(a), collapse = "x"), paste(dim(b), collapse = "x")))
  }
  if (!identical(names(a), names(b))) {
    return("column names differ")
  }

  n_bad   <- 0
  max_num <- 0
  first   <- NULL

  for (col in names(a)) {
    x <- a[[col]]
    y <- b[[col]]
    nx <- suppressWarnings(as.numeric(x))
    ny <- suppressWarnings(as.numeric(y))

    numeric_col <- all(is.na(x) == is.na(nx)) && all(is.na(y) == is.na(ny))

    if (numeric_col) {
      both_na <- is.na(nx) & is.na(ny)
      d <- abs(nx - ny)
      bad <- !both_na & (is.na(d) | d > tol)
      # Inf - Inf is NaN; equal infinities are not a difference.
      bad[!is.na(nx) & !is.na(ny) & is.infinite(nx) & nx == ny] <- FALSE
      if (any(!is.na(d) & is.finite(d))) max_num <- max(max_num, d[is.finite(d)], na.rm = TRUE)
    } else {
      bad <- !((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y))
    }

    if (any(bad)) {
      n_bad <- n_bad + sum(bad)
      if (is.null(first)) {
        i <- which(bad)[1]
        first <- sprintf("first at row %d, column '%s': '%s' vs '%s'", i, col, x[i], y[i])
      }
    }
  }

  if (n_bad == 0) return(NA_character_)
  sprintf("%d cell(s) differ (max numeric diff %.3g); %s", n_bad, max_num, first)
}

fa <- list_csv(base_dir)
fb <- list_csv(new_dir)

only_a <- setdiff(fa, fb)
only_b <- setdiff(fb, fa)
common <- sort(intersect(fa, fb))

problems <- 0

for (f in common) {
  res <- compare_one(read_plain(file.path(base_dir, f)), read_plain(file.path(new_dir, f)))
  if (is.na(res)) {
    cat(sprintf("  same  %s\n", f))
  } else {
    cat(sprintf("  DIFF  %s\n        %s\n", f, res))
    problems <- problems + 1
  }
}

for (f in only_a) { cat(sprintf("  MISSING in new   %s\n", f)); problems <- problems + 1 }
for (f in only_b) { cat(sprintf("  NEW (not in baseline)  %s\n", f)) }

cat(sprintf("\n%d file(s) compared, %d with differences, %d missing, %d new.\n",
            length(common), sum(problems) - length(only_a), length(only_a), length(only_b)))

quit(status = if (problems == 0) 0 else 1)
