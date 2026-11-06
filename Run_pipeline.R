# ==============================================================================
# MASTER RUN SCRIPT (State-Aware Version)
# ==============================================================================
# Author: Bioinformatics Analyst
# Description: Orchestrates the Varietal Identification Pipeline with Smart
#              Caching and Modular Execution Modes ("curation_only",
#              "assignment_only", "full").
#
# WHAT CHANGED IN THIS ITERATION
# ------------------------------
# - Sources R/00_distance_functions.R. The source glob was "^0[1-4]", which
#   would have silently skipped a 00_ file.
# - Cache invalidation now also considers PIPELINE_VERSION. Without this, the
#   first run after a change to the distance formulae would happily reuse stale
#   Phase-1 outputs and produce a mixture of old and new scales.
# - The threshold gate requires EVERY active pipeline to have a threshold, not
#   just one of them. Previously filling in only Nei satisfied the check, the
#   pipeline proceeded, and the remaining pipelines silently defaulted to 0.05
#   with a warning that is easy to miss in a long log - which for Allele
#   Fraction meant failing essentially every sample.
# - Step 3.5 now also builds R/05_Threshold_Decision_Support.R's empirical-null
#   decision table and plot, but ONLY when the run is about to pause. Steps 1-2
#   derive candidates from the reference panel, which is cleaner than any farmer
#   sample; the null instead asks how small a distance has to be before it stops
#   looking like an unrelated pair, which is the question the field data can
#   answer. It is advisory: nothing writes to config.yml, so the value Step 4
#   uses is always one a human typed.
# - The two-pass manual review pause is UNCHANGED in shape: compute distances,
#   plot distributions, halt, inspect, enter a value, re-source to continue.
#   It now also points at a decision sheet carrying the error rate each
#   candidate threshold implies.
# ==============================================================================

# --- Helper: Quiet Stop ---
stop_quietly <- function(msg = NULL) {
  if (!is.null(msg)) message(paste("\n->", msg, "\n"))
  opt <- options(show.error.messages = FALSE)
  on.exit(options(opt))
  stop()
}

# --- 1. Environment Setup ---
if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")
config <- yaml::read_yaml("config.yml")

# Dynamically source the pipeline scripts from the 'R' subfolder.
# The pattern deliberately covers 00-99 so shared helper files are included.
script_files <- list.files(path = "R", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)
if (length(script_files) == 0) stop("Pipeline scripts not found in the 'R' folder.")
script_files <- sort(script_files)          # 00 must load before 01-04
invisible(sapply(script_files, source))

# --- 2. Parse Execution Controls ---
run_mode  <- if (!is.null(config$run_mode)) config$run_mode else "full"
force_run <- if (!is.null(config$force_recalculate)) config$force_recalculate else FALSE

active_pipelines <- if (!is.null(config$pipelines)) config$pipelines else c("IBS", "Nei")

# Define expected cache targets
out_1 <- file.path(config$output_dir, "01_Reference_Characterization_Output", "Reference_Signatures.csv")
out_2 <- file.path(config$output_dir, "02_Threshold_Validation_Output", "Threshold_Suggestions.csv")
out_3 <- file.path(config$output_dir, "03_Score_Calculation_Output", "Farmer_vs_Reference_Distributions.pdf")

# --- 2b. Version-aware cache invalidation ---
# A cached output produced by an older version of the metrics is worse than no
# cache at all, because the mixture of scales is invisible in the results.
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

# --- 2c. Threshold gate ---
# Evaluated after Step 3, once we know which pipelines actually produced scores.
check_threshold_gate <- function(config, active_pipelines, scores_dir) {

  score_files <- Sys.glob(file.path(scores_dir, "Raw_Scores_*.csv"))
  detected <- sub("^Raw_Scores_(.*)\\.csv$", "\\1", basename(score_files))

  needed <- intersect(active_pipelines, detected)

  # Before Step 3 has run there is nothing to check against; fall back to the
  # historical "any threshold set" behaviour.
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

# ==============================================================================
# PHASE A: REFERENCE CURATION (Steps 1 & 2)
# ==============================================================================
if (run_mode %in% c("full", "curation_only")) {

  # Checkpoint Step 1
  if (file.exists(out_1) && !force_run) {
    message(">>> [CACHED] Step 1: Reference Characterization complete. Skipping...")
  } else {
    run_reference_characterization(config)
  }

  # Checkpoint Step 2
  if (file.exists(out_2) && !force_run) {
    message(">>> [CACHED] Step 2: Threshold Validation complete. Skipping...")
  } else {
    run_threshold_validation(config)
  }

  if (run_mode == "curation_only") {
    stop_quietly("Curation complete. Pipeline stopped as requested via run_mode: 'curation_only'.")
  }
}

# ==============================================================================
# PHASE B: ASSIGNMENT & SYNTHESIS (Steps 3 & 4)
# ==============================================================================
if (run_mode %in% c("full", "assignment_only")) {

  scores_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")

  # Checkpoint Step 3
  if (file.exists(out_3) && !force_run) {
    message(">>> [CACHED] Step 3: Score Calculation complete. Skipping...")
  } else {
    run_score_calculation(config)
  }

  # --- Step 3.5: Pause for Manual Threshold Review ---
  gate <- check_threshold_gate(config, active_pipelines, scores_dir)

  # --- Step 3.5a: Threshold decision support (empirical null) ---
  # Built only when it is about to be needed, i.e. when the run is about to
  # pause. Once the thresholds are in config.yml this is skipped and the second
  # pass goes straight to Step 4, so re-sourcing costs nothing.
  # Set 'threshold_support: always: true' in config.yml to build it every time.
  #
  # It is deliberately advisory: it writes a table and a plot and prints a
  # paste-ready block. It never edits config.yml, so the threshold that Step 4
  # reads is always the one a human typed.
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

  # Checkpoint Step 4 (Only executes if thresholds are set!)
  message("\n>>> THRESHOLDS DETECTED: Executing Final Classification <<<\n")
  run_classification(config)
}

message("\n>>> PIPELINE COMPLETED SUCCESSFULLY <<<")
