# ==============================================================================
# Title:       Check code unchanged
# Author:      Davis Gimode
# Description: This script checks that two versions of the R code differ only in
#              comments and layout.
# ==============================================================================
#
#   Rscript benchmarks/check_code_unchanged.R <old_dir> <new_dir>
#
# Each .R file found under both folders (matched by relative path) is parsed,
# comments are dropped, and the remaining token stream is compared. Changes to
# comments, blank lines, indentation or line breaks pass; any change to code,
# including a string literal or a message, fails.
#
# Exit status is 0 when every file passes and 1 otherwise.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript benchmarks/check_code_unchanged.R <old_dir> <new_dir>")
}
old_dir <- args[1]
new_dir <- args[2]

tokens <- function(path) {
  pd <- utils::getParseData(parse(path, keep.source = TRUE), includeText = TRUE)
  pd <- pd[pd$terminal & pd$token != "COMMENT", ]
  pd <- pd[order(pd$line1, pd$col1), ]
  paste(pd$token, pd$text, sep = "\t")
}

r_files <- function(d) {
  list.files(d, pattern = "\\.[Rr]$", recursive = TRUE)
}

common <- sort(intersect(r_files(old_dir), r_files(new_dir)))
failed <- 0

for (f in common) {
  a <- tokens(file.path(old_dir, f))
  b <- tokens(file.path(new_dir, f))

  if (identical(a, b)) {
    cat(sprintf("  code unchanged  %s\n", f))
  } else {
    n <- min(length(a), length(b))
    i <- which(a[seq_len(n)] != b[seq_len(n)])[1]
    if (is.na(i)) i <- n + 1
    cat(sprintf("  CODE CHANGED    %s (first difference at token %d: '%s' vs '%s')\n",
                f, i, sub("\t", " ", a[i]), sub("\t", " ", b[i])))
    failed <- failed + 1
  }
}

only_old <- setdiff(r_files(old_dir), r_files(new_dir))
only_new <- setdiff(r_files(new_dir), r_files(old_dir))
for (f in only_old) cat(sprintf("  only in old     %s\n", f))
for (f in only_new) cat(sprintf("  only in new     %s\n", f))

cat(sprintf("\n%d file(s) checked, %d with code changes.\n", length(common), failed))
quit(status = if (failed == 0) 0 else 1)
