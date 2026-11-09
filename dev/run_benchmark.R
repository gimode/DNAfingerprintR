# ==============================================================================
# Title:       Run one benchmark
# Author:      Davis Gimode
# Description: This script runs the pipeline and its tools on one benchmark
#              config, in a scratch project folder.
# ==============================================================================
#
#   Rscript dev/run_benchmark.R <benchmark_config.yml> <output_dir>
#
# The package version runs through the installed package (install it first,
# e.g. with R CMD INSTALL .; run_all.R does this). Older script versions of the
# pipeline are copied into the scratch folder and sourced. Nothing in the
# repository is modified.
#
# Paths in the benchmark config (input_file, metadata_file, external_pattern,
# curation$decision_file) are relative to the repository root. output_dir is
# taken from the command line.

suppressWarnings(suppressMessages(library(yaml)))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript dev/run_benchmark.R <benchmark_config.yml> <output_dir>")
}

repo_root <- normalizePath(".")
cfg_path  <- normalizePath(args[1], mustWork = TRUE)
out_dir   <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir   <- normalizePath(out_dir)

cfg <- yaml::read_yaml(cfg_path)

from_root <- function(p) {
  if (is.null(p) || !nzchar(p)) return(p)
  file.path(repo_root, p)
}

cfg$input_file       <- from_root(cfg$input_file)
cfg$metadata_file    <- from_root(cfg$metadata_file)
cfg$external_pattern <- from_root(cfg$external_pattern)
if (!is.null(cfg$curation$decision_file)) {
  cfg$curation$decision_file <- from_root(cfg$curation$decision_file)
}
cfg$output_dir        <- out_dir
cfg$force_recalculate <- TRUE

for (f in c(cfg$input_file, cfg$metadata_file)) {
  if (!file.exists(f)) stop("Benchmark input not found: ", f)
}

# Keep a copy of the exact config next to the outputs
yaml::write_yaml(cfg, file.path(out_dir, "benchmark_config_used.yml"))

# Scratch project folder holding the config
work <- file.path(tempdir(), paste0("bench_", basename(out_dir)))
unlink(work, recursive = TRUE)
dir.create(work, recursive = TRUE)
yaml::write_yaml(cfg, file.path(work, "config.yml"))

# The explorer's proposals go to the output folder (older versions wrote to
# curation$decision_file, so it is redirected for those too)
explorer_cfg <- cfg
explorer_cfg$curation$decision_file <- file.path(
  out_dir, "Curation_Explorer_Output", "Synonym_Decisions_proposed.csv")

started <- Sys.time()
setwd(work)

if (file.exists(file.path(repo_root, "DESCRIPTION"))) {
  # Package version: run through the installed package, as a user would
  suppressMessages(library(consensuspipeline))
  run_pipeline()
  run_handover(cfg)
  explore_reference_dendrogram(explorer_cfg)
} else {
  # Script versions (tags baseline-v8 to baseline-3): copy the scripts in
  dir.create("R")
  file.copy(list.files(file.path(repo_root, "R"), full.names = TRUE), "R")
  file.copy(file.path(repo_root, "Run_pipeline.R"), ".")
  find_tool <- function(name) {
    p <- c(file.path(repo_root, "tools", name), file.path(repo_root, name))
    p[file.exists(p)][1]
  }
  handover_src <- find_tool("handover_preprocessing.R")
  explorer_src <- find_tool("helper_dendrogram_explorer.R")
  for (f in c(handover_src, explorer_src)) if (!is.na(f)) file.copy(f, ".")

  source("Run_pipeline.R", echo = FALSE)
  if (!is.na(handover_src)) {
    source(basename(handover_src))
    run_handover_preprocessing(cfg)
  }
  if (!is.na(explorer_src)) {
    source(basename(explorer_src))
    explore_reference_dendrogram(explorer_cfg)
  }
}
setwd(repo_root)

# Package versions matter: the IBS distances come from SNPRelate, so a
# different version can move them slightly.
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat(sprintf("\nBenchmark finished in %.1f min: %s\n",
            as.numeric(difftime(Sys.time(), started, units = "mins")), out_dir))
