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
# Usage, from the project root: source("Run_pipeline.R")
# ==============================================================================

# 1. Setup ---------------------------------------------------------------------

# Stop without printing an error trace
stop_quietly <- function(msg = NULL) {
  if (!is.null(msg)) message(paste("\n->", msg, "\n"))
  opt <- options(show.error.messages = FALSE)
  on.exit(options(opt))
  stop()
}

if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")
config <- yaml::read_yaml("config.yml")

# Load every R/NN_*.R script, in order
script_files <- list.files(path = "R", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)
if (length(script_files) == 0) stop("Pipeline scripts not found in the 'R' folder.")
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
    message(">>> Recalculating from Step 1 so that all scales are consistent.\n")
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
      message("\n>>> [WARNING] Threshold decision support failed. The Step 2")
      message(">>>           candidates in Threshold_Decision_Sheet.csv are")
      message(">>>           unaffected and can still be used.\n")
    }
  }

  if (!gate$ok) {

    message("\n========================================================")
    message("PIPELINE PAUSED: THRESHOLD REVIEW REQUIRED")
    message("========================================================")

    if (length(gate$missing) > 0) {
      message("Thresholds are still missing for: ",
              paste(gate$missing, collapse = ", "))
      message("(Every active pipeline needs one. A pipeline left blank would")
      message(" silently default to 0.05, which is far too strict for some")
      message(" metrics and would quietly push samples into Tiers 3 and 4.)")
      message("")
    }

    message("Everything you need is in 03_Score_Calculation_Output/.")
    message("")
    message("1. Open 'Threshold_Decision_Table.csv'. One row per candidate")
    message("   threshold, with what it costs and what it buys:")
    message("     null_fpr      share of UNRELATED sample-variety pairs that")
    message("                   would slip under this distance. This is the")
    message("                   false-positive rate you are choosing.")
    message("     farmer_pass   share of farmer samples it would pass.")
    message("     bin_pass_sd   how unevenly it treats the varieties. A large")
    message("                   value means the cut is selecting varieties")
    message("                   rather than match quality.")
    message("     youden_J      agreement with trusted-source labels, if any")
    message("                   were configured. Higher is better.")
    message("2. Open 'Plot_Threshold_Decision.pdf'. Black is the farmer")
    message("   best-match distribution, red is the unrelated-pair null. Your")
    message("   threshold belongs where the black mass clears the red.")
    message("3. Optional cross-checks in the same folder:")
    message("     Threshold_Decision_Sheet.csv         - the Step 2 reference-panel view")
    message("     Farmer_vs_Reference_Distributions.pdf")
    message("     Threshold_Decision_Per_Variety.csv   - diagnostic only")
    message("4. Open 'config.yml' and fill in the 'thresholds:' block.")
    message("   Accepted values: a number, or one of")
    message("     median       - typical replicate distance")
    message("     permissive   - 95th percentile across varieties")
    message("     calibrated   - the value giving 5% false negatives")
    message("     per_variety  - each bin's own shrunk, neighbour-capped value")
    message("   A number from the decision table is the recommended route: it")
    message("   carries a stated false-positive rate, which the keywords do not.")
    message("5. Source this script again to execute Phase 2.")
    message("========================================================")

    stop_quietly("Waiting for user threshold inputs in config.yml. Script halted gracefully.")
  }

  # Step 4
  message("\n>>> THRESHOLDS DETECTED: Executing Final Classification <<<\n")
  run_classification(config)
}

message("\n>>> PIPELINE COMPLETED SUCCESSFULLY <<<")
