# ==============================================================================
# Title:       Run pipeline
# Author:      Davis Gimode
# Description: This script holds run_pipeline(), which runs the pipeline from
#              a project's config.yml, skipping steps whose outputs already
#              exist.
#
# Workflow:
#   1. Read the config
#   2. Cache checks
#   3. Reference curation (steps 1-2)
#   4. Assignment and synthesis (steps 3-4), with a pause for thresholds
# ==============================================================================


#' Run the pipeline
#'
#' Runs the steps set by `run_mode` in the project's config file. Steps whose
#' outputs already exist are skipped unless `force_recalculate` is true or the
#' outputs came from a different pipeline version. The first time step 3 runs,
#' the pipeline pauses so thresholds can be entered in the config; run it
#' again afterwards to finish.
#'
#' Paths in the config are read relative to the working directory, so call this
#' from the project folder (opening the project's `.Rproj` file does that).
#'
#' @param config_file Path to the project's config file.
#' @return Invisibly, one of `"curation_complete"`, `"paused"` or
#'   `"complete"`.
#' @export
run_pipeline <- function(config_file = "config.yml") {

  # 1. Read the config ---------------------------------------------------------
  if (!file.exists(config_file)) {
    stop("No ", config_file, " in the working directory (", getwd(), "). ",
         "Set the working directory to your project folder first.", call. = FALSE)
  }
  config <- yaml::read_yaml(config_file)

  run_mode  <- config$run_mode %||% "full"
  force_run <- isTRUE(config$force_recalculate)
  active_pipelines <- config$pipelines %||% c("IBS", "Nei")

  # Outputs used to tell whether each step has already run
  out_1 <- file.path(config$output_dir, "01_Reference_Characterization_Output", "Reference_Signatures.csv")
  out_2 <- file.path(config$output_dir, "02_Threshold_Validation_Output", "Threshold_Suggestions.csv")
  out_3 <- file.path(config$output_dir, "03_Score_Calculation_Output", "Farmer_vs_Reference_Distributions.pdf")

  # 2. Cache checks ------------------------------------------------------------
  # Recompute from step 1 if the outputs came from a different pipeline
  # version, to prevent mixing old and new scales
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

  message("\n========================================================")
  message(paste("PIPELINE INITIALIZED | Mode:", toupper(run_mode), "| Version:", PIPELINE_VERSION))
  message("========================================================")

  # 3. Reference curation (steps 1-2) ------------------------------------------
  if (run_mode %in% c("full", "curation_only")) {

    if (file.exists(out_1) && !force_run) {
      message(">>> [CACHED] Step 1: Reference Characterization complete. Skipping...")
    } else {
      run_reference_characterization(config)
    }

    if (file.exists(out_2) && !force_run) {
      message(">>> [CACHED] Step 2: Threshold Validation complete. Skipping...")
    } else {
      run_threshold_validation(config)
    }

    if (run_mode == "curation_only") {
      message("\n-> Curation complete. Pipeline stopped as requested via run_mode: 'curation_only'.\n")
      return(invisible("curation_complete"))
    }
  }

  # 4. Assignment and synthesis (steps 3-4) ------------------------------------
  if (run_mode %in% c("full", "assignment_only")) {

    scores_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")

    if (file.exists(out_3) && !force_run) {
      message(">>> [CACHED] Step 3: Score Calculation complete. Skipping...")
    } else {
      run_score_calculation(config)
    }

    # Step 3.5: threshold check
    gate <- check_threshold_gate(config, active_pipelines, scores_dir)

    # Decision support runs only when the pipeline is about to pause (or when
    # threshold_support: always is true)
    if (!gate$ok || isTRUE(config$threshold_support$always)) {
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
      message("3. Run run_pipeline() again to finish")
      message("========================================================")
      return(invisible("paused"))
    }

    # Step 4
    message("\n>>> Thresholds found: running step 4 <<<\n")
    run_classification(config)
  }

  message("\n>>> PIPELINE COMPLETED SUCCESSFULLY <<<")
  invisible("complete")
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
