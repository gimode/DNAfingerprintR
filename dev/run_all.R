# ==============================================================================
# Title:       Run all benchmarks
# Author:      Davis Gimode
# Description: This script runs every benchmark and compares each with a baseline.
# ==============================================================================
#
#   Rscript dev/run_all.R <output_root> [baseline_root]
#
# Each benchmark in dev/configs/ is run into <output_root>/<name>. The
# maize benchmark is skipped when its private data is not present. When a
# baseline root is given, each run is compared with <baseline_root>/<name>.
# Exit status is 1 if any run fails or differs from its baseline.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript dev/run_all.R <output_root> [baseline_root]")
}
out_root  <- args[1]
base_root <- if (length(args) >= 2) args[2] else NA

rscript <- file.path(R.home("bin"), "Rscript")

# Install the package from this checkout so the runs use the current code
if (file.exists("DESCRIPTION")) {
  rc <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-test-load", "."),
                stdout = FALSE, stderr = FALSE)
  if (rc != 0) stop("Package install failed; run R CMD INSTALL . to see why.")
}
configs <- list.files(file.path("dev", "configs"), pattern = "\\.yml$", full.names = TRUE)
status  <- c()

for (cfg in configs) {
  name <- sub("\\.yml$", "", basename(cfg))

  if (name == "maize_ss" && !file.exists(file.path("dev", "local", "maize_ss"))) {
    cat(sprintf("%-28s skipped (no local data)\n", name))
    next
  }

  out <- file.path(out_root, name)
  log <- paste0(out, ".log")
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  rc <- system2(rscript, c("dev/run_benchmark.R", cfg, out), stdout = log, stderr = log)
  if (rc != 0) {
    cat(sprintf("%-28s RUN FAILED (see %s)\n", name, log))
    status[name] <- "failed"
    next
  }

  if (is.na(base_root)) {
    cat(sprintf("%-28s done\n", name))
    status[name] <- "done"
    next
  }

  cmp <- suppressWarnings(system2(rscript, c("dev/compare_outputs.R",
                                             file.path(base_root, name), out),
                                  stdout = TRUE, stderr = TRUE))
  ok <- is.null(attr(cmp, "status"))
  cat(sprintf("%-28s %s\n", name, if (ok) "matches baseline" else "DIFFERS from baseline"))
  if (!ok) cat(paste0("    ", grep("DIFF|MISSING|differ", cmp, value = TRUE)), sep = "\n")
  status[name] <- if (ok) "same" else "differs"
}

quit(status = if (all(status %in% c("done", "same"))) 0 else 1)
