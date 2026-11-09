# ==============================================================================
# Title:       Run pipeline
# Author:      Davis Gimode
# Description: This script runs the variety identification pipeline from
#              config.yml, skipping steps whose outputs already exist.
#
# Workflow:
#   1. Setup
#   2. Run settings and cache checks
#   3. Reference curation (steps 1-2)
#   4. Assignment and synthesis (steps 3-4), with a pause for thresholds
#
# Usage: set the working directory to your project folder (the one holding
# config.yml), then source this script from wherever the pipeline is kept:
#   setwd("D:/projects/maize_ss")
#   source("C:/tools/consensus_pipeline/Run_pipeline.R")
# ==============================================================================

# 1. Setup ---------------------------------------------------------------------

# Stop without printing an error trace
stop_quietly <- function(msg = NULL) {
  if (!is.null(msg)) message(paste("\n->", msg, "\n"))
  opt <- options(show.error.messages = FALSE)
  on.exit(options(opt))
  stop()
}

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

if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")
if (!file.exists("config.yml")) {
  stop("No config.yml in the working directory (", getwd(), "). ",
       "Set the working directory to your project folder first.", call. = FALSE)
}
config <- yaml::read_yaml("config.yml")

# Load every R/NN_*.R script from the pipeline folder, in order
script_files <- list.files(path = file.path(PIPELINE_DIR, "R"),
                           pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)
if (length(script_files) == 0) stop("Pipeline scripts not found in ", file.path(PIPELINE_DIR, "R"))
script_files <- sort(script_files)          # 00 must load before 01-05
invisible(sapply(script_files, source))

# 2. Run settings and cache checks ---------------------------------------------
run_mode  <- if (!is.null(config$run_mode)) config$run_mode else "full"
force_run <- if (!is.null(config$force_recalculate)) config$force_recalculate else FALSE

active_pipelines <- if (!is.null(config$pipelines)) config$pipelines else c("IBS", "Nei")

# Outputs used to tell whether each step has already run
out_1 <- file.path(config$output_dir, "01_Reference_Characterization_Output", "Reference_Signatures.csv")
out_2 <- file.path(config$output_dir, "02_Threshold_Validation_Output", "Threshold_Suggestions.csv")
out_3 <- file.path(config$output_dir, "03_Score_Calculation_Output", "Farmer_vs_Reference_Distributions.pdf")

# Recompute from step 1 if the outputs came from a different pipeline version,
# to prevent mixing old and new scales
stamp_path <- file.path(config$output_dir, "01_Reference_Characterization_Output", "pipeline_config.rds")

if (!force_run && file.exists(stamp_path)) {
  stamp <- try(readRDS(stamp_path), silent = TRUE)
  cached_version <- if (inherits(stamp, "try-error")) NA_character_ else (stamp$pipeline_version %||% NA_character_)

  if (is.na(cached_version) || !identical(cached_version, PIPELINE_VERSION)) {
    message("\n>>> [CACHE INVALIDATED] Existing outputs were produced by pipeline version '",
            ifelse(is.na(cached_version), "unknown", cached_version),
            "'; this is version '", PIPELINE_VERSION, "'.")
    message(">>> Recalculating from step 1.\n")
    force_run <- TRUE
  }
}

# Thresholds are needed for every pipeline that produced scores in step 3
check_threshold_gate <- function(config, active_pipelines, scores_dir) {

  score_files <- Sys.glob(file.path(scores_dir, "Raw_Scores_*.csv"))
  detected <- sub("^Raw_Scores_(.*)\\.csv$", "\\1", basename(score_files))

  needed <- intersect(active_pipelines, detected)

  # Before step 3 has run, any threshold counts
  if (length(needed) == 0) {
    any_set <- FALSE
    if (!is.null(config$thresholds)) {
      any_set <- any(sapply(active_pipelines, function(p) !is.null(config$thresholds[[p]])))
    }
    return(list(ok = any_set, missing = character(0), needed = character(0)))
  }

  missing <- needed[sapply(needed, function(p) is.null(config$thresholds[[p]]))]

  list(ok = length(missing) == 0, missing = missing, needed = needed)
}

message("\n========================================================")
message(paste("PIPELINE INITIALIZED | Mode:", toupper(run_mode), "| Version:", PIPELINE_VERSION))
message("========================================================")

# 3. Reference curation (steps 1-2) --------------------------------------------
if (run_mode %in% c("full", "curation_only")) {

  # Step 1
  if (file.exists(out_1) && !force_run) {
    message(">>> [CACHED] Step 1: Reference Characterization complete. Skipping...")
  } else {
    run_reference_characterization(config)
  }

  # Step 2
  if (file.exists(out_2) && !force_run) {
    message(">>> [CACHED] Step 2: Threshold Validation complete. Skipping...")
  } else {
    run_threshold_validation(config)
  }

  if (run_mode == "curation_only") {
    stop_quietly("Curation complete. Pipeline stopped as requested via run_mode: 'curation_only'.")
  }
}

# 4. Assignment and synthesis (steps 3-4) --------------------------------------
if (run_mode %in% c("full", "assignment_only")) {

  scores_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")

  # Step 3
  if (file.exists(out_3) && !force_run) {
    message(">>> [CACHED] Step 3: Score Calculation complete. Skipping...")
  } else {
    run_score_calculation(config)
  }

  # Step 3.5: threshold check
  gate <- check_threshold_gate(config, active_pipelines, scores_dir)

  # Decision support runs only when the pipeline is about to pause (or when
  # threshold_support: always is true)
  build_support <- (!gate$ok || isTRUE(config$threshold_support$always)) &&
                   exists("run_threshold_decision_support")

  if (build_support) {
    support <- try(run_threshold_decision_support(config), silent = FALSE)
    if (inherits(support, "try-error")) {
      message("\n>>> [WARNING] Threshold decision support failed. The step 2")
      message(">>> candidates in Threshold_Decision_Sheet.csv can still be used.\n")
    }
  }

  if (!gate$ok) {

    needed <- if (length(gate$missing) > 0) gate$missing else active_pipelines

    message("\n========================================================")
    message("PIPELINE PAUSED: thresholds needed for ", paste(needed, collapse = ", "))
    message("========================================================")
    message("1. Review Threshold_Decision_Table.csv and Plot_Threshold_Decision.pdf")
    message("   in 03_Score_Calculation_Output/")
    message("2. Enter a value for each pipeline under 'thresholds:' in config.yml")
    message("   (a number, or median / permissive / calibrated / per_variety)")
    message("3. Run Run_pipeline.R again to finish")
    message("========================================================")

    stop_quietly("Stopped until thresholds are set in config.yml.")
  }

  # Step 4
  message("\n>>> Thresholds found: running step 4 <<<\n")
  run_classification(config)
}

message("\n>>> PIPELINE COMPLETED SUCCESSFULLY <<<")
