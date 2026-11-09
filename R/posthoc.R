# ==============================================================================
# Title:       Post-hoc thresholds
# Author:      Davis Gimode
# Description: This script holds posthoc_thresholds(), which builds the
#              threshold decision table for a finished or archived run without
#              running the pipeline.
#
# It uses the same code as step 3.5 (05_Threshold_Decision_Support.R) and
# writes only to that run's 03_Score_Calculation_Output/. The config file is not
# changed.
# ==============================================================================


#' Rebuild the threshold decision table for an existing run
#'
#' Useful for revisiting the thresholds of a finished or archived run, or for
#' trying another target false-positive rate without editing the config.
#'
#' @param config_file Path to the project's config file (threshold settings,
#'   pipelines and metadata are read from it).
#' @param output_dir Run to assess. `NULL` uses `output_dir` from the config.
#' @param target_fpr Target false-positive rate for this table only. `NULL`
#'   uses the config value.
#' @return Invisibly, the decision table, recommended values and per-variety
#'   diagnostic.
#' @export
posthoc_thresholds <- function(config_file = "config.yml",
                               output_dir  = NULL,
                               target_fpr  = NULL) {

  config <- yaml::read_yaml(config_file)

  if (!is.null(output_dir)) config$output_dir <- output_dir
  if (!is.null(target_fpr)) config$threshold_support$target_fpr <- target_fpr

  # Always build the table
  config$threshold_support$always <- TRUE

  result <- run_threshold_decision_support(config)

  message("\nNothing was changed. To apply a value, type it into the")
  message("'thresholds:' block of config.yml and run run_pipeline() again.")

  invisible(result)
}
