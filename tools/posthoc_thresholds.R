# ==============================================================================
# Title:       Post-hoc thresholds
# Author:      Davis Gimode
# Description: This script builds the threshold decision table for a finished
#              or archived run, without running the pipeline.
#
# Workflow:
#   1. Settings
#   2. Run
#
# It uses the same code as step 3.5 (R/05_Threshold_Decision_Support.R) and
# writes only to that run's 03_Score_Calculation_Output/. config.yml is not
# changed.
#
# Usage: set the values below, then from the project root
#   source("tools/posthoc_thresholds.R")
# ==============================================================================


# 1. Settings ------------------------------------------------------------------

# Config to read settings from (threshold_support, pipelines, metadata_file)
POSTHOC_CONFIG <- "config.yml"

# Run to assess. NULL uses output_dir from the config, e.g.
#   POSTHOC_OUTPUT_DIR <- "output/archived_run"
POSTHOC_OUTPUT_DIR <- NULL

# Target false-positive rate for this run only. NULL uses the config value.
POSTHOC_TARGET_FPR <- NULL


# 2. Run -----------------------------------------------------------------------

if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")

config <- yaml::read_yaml(POSTHOC_CONFIG)

if (!is.null(POSTHOC_OUTPUT_DIR)) {
  config$output_dir <- POSTHOC_OUTPUT_DIR
}
if (!is.null(POSTHOC_TARGET_FPR)) {
  config$threshold_support$target_fpr <- POSTHOC_TARGET_FPR
}

# Always build the table
config$threshold_support$always <- TRUE

# Find the pipeline folder from the location of this script, so the pipeline
# can be run from any project folder
PIPELINE_DIR <- local({
  this_file <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) { this_file <- f; break }
  }
  if (is.null(this_file)) {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(arg) > 0) this_file <- sub("^--file=", "", arg[1])
  }
  if (is.null(this_file)) {
    # Not run from a file: use a value set earlier, or the working directory
    if (exists("PIPELINE_DIR", envir = globalenv())) return(get("PIPELINE_DIR", envir = globalenv()))
    here <- getwd()
  } else {
    here <- dirname(normalizePath(this_file))
  }
  if (dir.exists(file.path(here, "R"))) here else dirname(here)
})

source(file.path(PIPELINE_DIR, "R", "00_distance_functions.R"))
source(file.path(PIPELINE_DIR, "R", "05_Threshold_Decision_Support.R"))

posthoc_result <- run_threshold_decision_support(config)

message("\nNothing was changed. To apply a value, type it into the")
message("'thresholds:' block of config.yml and re-source Run_pipeline.R.")
