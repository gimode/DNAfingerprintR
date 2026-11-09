# ==============================================================================
# Title:       Compare runs
# Author:      Davis Gimode
# Description: This script holds compare_runs(), which compares the CSV outputs
#              of two runs cell by cell.
# ==============================================================================


#' Compare the outputs of two runs
#'
#' Every CSV found in both output folders (matched by path) is compared cell by
#' cell. Numbers count as equal when they differ by no more than `tolerance`;
#' everything else must match exactly. Rows are compared in file order.
#'
#' @param old_dir,new_dir Output folders of the two runs.
#' @param tolerance Largest numeric difference treated as equal.
#' @param ignore File names to skip, such as files holding run dates.
#' @return Invisibly, a data frame with one row per file: `file`, `status`
#'   (`same`, `DIFF`, `only in old` or `only in new`) and `detail`.
#' @export
#' @examples
#' \dontrun{
#' compare_runs("D:/projects/old_run/output", "output")
#' }
compare_runs <- function(old_dir, new_dir, tolerance = 1e-9,
                         ignore = "Variety_Assignment_RunConstants.csv") {

  list_csv <- function(d) {
    f <- list.files(d, pattern = "\\.csv$", recursive = TRUE)
    f[!basename(f) %in% ignore]
  }
  read_plain <- function(path) {
    utils::read.csv(path, colClasses = "character", check.names = FALSE,
                    na.strings = c("NA", ""), stringsAsFactors = FALSE)
  }

  fa <- list_csv(old_dir)
  fb <- list_csv(new_dir)

  rows <- list()
  for (f in sort(intersect(fa, fb))) {
    detail <- compare_tables(read_plain(file.path(old_dir, f)),
                             read_plain(file.path(new_dir, f)), tolerance)
    rows[[f]] <- data.frame(file = f, status = if (is.na(detail)) "same" else "DIFF",
                            detail = if (is.na(detail)) "" else detail)
  }
  for (f in setdiff(fa, fb)) rows[[f]] <- data.frame(file = f, status = "only in old", detail = "")
  for (f in setdiff(fb, fa)) rows[[f]] <- data.frame(file = f, status = "only in new", detail = "")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  for (i in seq_len(nrow(out))) {
    cat(sprintf("  %-12s %s\n", out$status[i], out$file[i]))
    if (nzchar(out$detail[i])) cat(sprintf("               %s\n", out$detail[i]))
  }
  cat(sprintf("\n%d file(s) compared, %d different, %d only in old, %d only in new.\n",
              sum(out$status %in% c("same", "DIFF")), sum(out$status == "DIFF"),
              sum(out$status == "only in old"), sum(out$status == "only in new")))

  invisible(out)
}


# NA when two tables match, otherwise a short description of the first difference
compare_tables <- function(a, b, tolerance) {

  if (!identical(dim(a), dim(b))) {
    return(sprintf("dimensions differ: %s vs %s",
                   paste(dim(a), collapse = "x"), paste(dim(b), collapse = "x")))
  }
  if (!identical(names(a), names(b))) return("column names differ")

  n_bad <- 0
  first <- NULL

  for (col in names(a)) {
    x  <- a[[col]]
    y  <- b[[col]]
    nx <- suppressWarnings(as.numeric(x))
    ny <- suppressWarnings(as.numeric(y))

    numeric_col <- all(is.na(x) == is.na(nx)) && all(is.na(y) == is.na(ny))

    bad <- if (numeric_col) {
      d <- abs(nx - ny)
      out <- !(is.na(nx) & is.na(ny)) & (is.na(d) | d > tolerance)
      out[!is.na(nx) & !is.na(ny) & is.infinite(nx) & nx == ny] <- FALSE
      out
    } else {
      !((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y))
    }

    if (any(bad)) {
      n_bad <- n_bad + sum(bad)
      if (is.null(first)) {
        i <- which(bad)[1]
        first <- sprintf("first at row %d, column '%s': '%s' vs '%s'", i, col, x[i], y[i])
      }
    }
  }

  if (n_bad == 0) NA_character_ else sprintf("%d cell(s) differ; %s", n_bad, first)
}
