# ==============================================================================
# POST-HOC THRESHOLDS - STANDALONE ENTRY POINT
# ==============================================================================
# The estimator itself lives in R/05_Threshold_Decision_Support.R and is run
# automatically by Run_pipeline.R at the Step 3.5 pause. This script is the
# manual door into the same code, for when you want the table WITHOUT running
# the pipeline:
#
#   - a run that already finished, whose thresholds you want to revisit
#   - an archived output folder from an earlier iteration
#   - trying a different target FPR without editing config.yml
#
# It is read-only. It writes the decision table, the per-variety diagnostic and
# the plot into that run's 03_Score_Calculation_Output/, and changes nothing
# else. In particular it never edits config.yml and never re-runs Step 4.
#
# HOW TO USE
#   1. Set the three values below.
#   2. From the project root:  source("tools/posthoc_thresholds.R")
# ==============================================================================


# ==============================================================================
# SECTION 1: SETTINGS
# ==============================================================================

# The config to read defaults from. Its 'threshold_support:' block, pipelines
# and metadata_file are all reused, so the table matches what the pipeline
# itself would have produced.
POSTHOC_CONFIG <- "config.yml"

# Which run to assess. NULL means "whatever output_dir config.yml points at".
# Set it to look at a different or archived run, e.g.
#   POSTHOC_OUTPUT_DIR <- "SS_archived_output_maize_all_pipelines_median_bin"
POSTHOC_OUTPUT_DIR <- NULL

# Override the dial for this one look. NULL means "use config.yml".
POSTHOC_TARGET_FPR <- NULL


# ==============================================================================
# SECTION 2: RUN
# ==============================================================================

if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")

config <- yaml::read_yaml(POSTHOC_CONFIG)

if (!is.null(POSTHOC_OUTPUT_DIR)) {
  config$output_dir <- POSTHOC_OUTPUT_DIR
}
if (!is.null(POSTHOC_TARGET_FPR)) {
  config$threshold_support$target_fpr <- POSTHOC_TARGET_FPR
}

# Always build the table here - that is the only reason to run this script.
config$threshold_support$always <- TRUE

source(file.path("R", "05_Threshold_Decision_Support.R"))

posthoc_result <- run_threshold_decision_support(config)

message("\nNothing was changed. To apply a value, type it into the")
message("'thresholds:' block of config.yml and re-source Run_pipeline.R.")
