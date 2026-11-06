# =============================================================================
# SCRIPT: 02_Threshold_Validation.R
# =============================================================================
# Author: Bioinformatics Analyst
#
# OBJECTIVE
# ---------
# 1. Loads the reference distance matrices produced by script 01.
# 2. Performs leave-one-out validation on reference replicates - now recording
#    whether each call was CORRECT, which turns the exercise into a genuine
#    calibration rather than a description.
# 3. Emits threshold recommendations, an FNR/FPR calibration curve, and the
#    per-metric scale constants that scripts 03 and 04 need to put different
#    metrics on a common footing.
#
# WHAT CHANGED IN THIS ITERATION
# ------------------------------
# - The distance matrices are LOADED from script 01 rather than recomputed. The
#   duplicate implementations were the reason farmer scores and reference
#   thresholds could drift onto different scales.
# - Leave-one-out now records Correct / Incorrect. The truth was always known
#   and was previously discarded, so thresholds could only ever be described
#   ("the median of best-match scores") rather than justified ("this threshold
#   costs 4% false negatives and 11% false positives on your own panel").
# - Validation is now performed at REPRESENTATIVE LABEL level as well as at
#   sample level, because the label is the unit classification reports.
# - Testable samples are selected on LABEL replication rather than variety
#   replication: if a variety has one sample but shares a bin with a synonym
#   that has three, a correct answer IS reachable and the sample is informative.
# - Metric_Scale_Constants.csv is new. Every metric has a different noise floor
#   (two replicates of one variety are not at distance zero), so a raw ratio
#   such as d2/d1 is compressed toward 1 by that floor - badly for Allele
#   Fraction, which has the largest floor. These constants let script 04 express
#   quality on a common 0-1 scale instead.
#
# CAVEAT WORTH REPEATING IN ANY WRITE-UP
# --------------------------------------
# Technical replicates share DNA extraction and plate, so the floor derived here
# is optimistic. Biological replicates would give the honest yardstick.
# =============================================================================


# =============================================================================
# SECTION 1: LIBRARIES & DATA LOADING
# =============================================================================

install_and_load_validation_packages <- function() {
  cat("--- Loading packages ---\n")
  required_packages <- c("tidyverse", "reshape2", "SNPRelate", "ggplot2")

  for (pkg in required_packages) {
    if (!require(pkg, character.only = TRUE)) {
      if (pkg == "SNPRelate") {
        if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
        BiocManager::install("SNPRelate")
        library(pkg, character.only = TRUE)
      } else {
        install.packages(pkg)
        library(pkg, character.only = TRUE)
      }
    }
  }
}


# --- Helper: Load reference metadata and the bin lookup ---------------------
load_reference_metadata <- function(input_dir, metadata_file, rep_col = NULL) {

  cat("--- Step 1: Loading reference metadata from Phase 1 ---\n")

  lookup_path <- file.path(input_dir, "Reference_Set_Lookup_Table.csv")
  counts_path <- file.path(input_dir, "filtered_raw_counts.csv")

  if (!file.exists(lookup_path)) stop("Reference_Set_Lookup_Table.csv missing. Run Script 01 first.")

  ref_lookup_table <- read_csv_ids_as_character(lookup_path)
  metadata         <- read_csv_ids_as_character(metadata_file)

  if (!is.null(rep_col) && rep_col %in% colnames(metadata)) {
    metadata$reference <- metadata[[rep_col]]
  }

  # The surviving sample set is defined by what script 01 actually wrote.
  filtered_samples <- colnames(utils::read.csv(counts_path, check.names = FALSE, nrows = 1))[-1]

  references_meta <- metadata %>%
    filter(reference != "None", short_name %in% filtered_samples) %>%
    mutate(short_name = as.character(short_name)) %>%
    select(short_name, reference_variety = reference) %>%
    left_join(ref_lookup_table, by = "reference_variety") %>%
    mutate(representative_label = coalesce(representative_label, reference_variety))

  cat(paste0("  - ", nrow(references_meta), " reference samples across ",
             dplyr::n_distinct(references_meta$reference_variety), " named varieties and ",
             dplyr::n_distinct(references_meta$representative_label), " bins.\n"))

  references_meta
}


# --- Helper: Load (or, as a fallback, rebuild) the reference matrices -------
# Loading is strongly preferred: it guarantees that the scale thresholds are
# derived on is byte-for-byte the scale farmer samples will be scored on. The
# rebuild path exists only so an older output directory does not hard-fail, and
# it calls the SAME shared functions, so no formula is duplicated.
load_reference_matrices <- function(input_dir, ref_names, config, run_af) {

  cat("\n--- Step 2: Loading reference distance matrices ---\n")

  files <- Sys.glob(file.path(input_dir, "Reference_Matrix_*.csv"))
  matrices <- list()

  for (f in files) {
    p_name <- sub("^Reference_Matrix_(.*)\\.csv$", "\\1", basename(f))
    m <- read_square_matrix(f)
    matrices[[p_name]] <- m
    cat(paste0("  - Loaded ", p_name, " (", nrow(m), " x ", ncol(m), ")\n"))
  }

  if (length(matrices) == 0) {
    cat("  - No saved matrices found; rebuilding from filtered counts.\n")
    cat("    (Re-run step 1 with force_recalculate: true to avoid this path.)\n")

    counts <- read_csv_ids_as_character(file.path(input_dir, "filtered_raw_counts.csv"),
                                        check.names = FALSE)
    snps   <- unique(counts$MarkerName)

    ref_counts <- as.matrix(counts[seq(1, nrow(counts), 2), -1])
    alt_counts <- as.matrix(counts[seq(2, nrow(counts), 2), -1])
    rownames(ref_counts) <- snps
    rownames(alt_counts) <- snps

    keep <- intersect(ref_names, colnames(ref_counts))
    min_overlap <- (config$distance %||% list())$min_pair_overlap %||% 0.3

    matrices$Nei <- calc_nei_distance(
      ref_counts[, keep, drop = FALSE],
      alt_counts[, keep, drop = FALSE],
      min_overlap_frac = min_overlap
    )

    geno_path <- file.path(input_dir, "filtered_genotypes_uncalled.csv")
    if (file.exists(geno_path)) {
      geno <- as.matrix(read_matrix_ids_as_character(geno_path))
      matrices$IBS <- calc_ibs_distance(
        geno, work_dir = input_dir,
        min_overlap_frac = min_overlap,
        sample_ids = intersect(keep, rownames(geno))
      )
    }

    if (run_af) {
      dcfg <- config$distance %||% list()
      p <- allele_fraction_matrix(
        ref_counts[, keep, drop = FALSE],
        alt_counts[, keep, drop = FALSE],
        min_depth = dcfg$af_min_depth %||% 5,
        shrink    = isTRUE(dcfg$af_shrinkage)
      )
      matrices$Allele_Fraction <- calc_af_distance(p, min_overlap_frac = min_overlap)
    }
  }

  matrices
}


# --- Helper: Load the label-level matrices (for separation) -----------------
load_label_matrices <- function(input_dir) {

  files <- Sys.glob(file.path(input_dir, "Reference_Label_Matrix_*.csv"))
  out <- list()

  for (f in files) {
    p_name <- sub("^Reference_Label_Matrix_(.*)\\.csv$", "\\1", basename(f))
    m <- read_square_matrix(f)
    out[[p_name]] <- m
  }

  out
}


# =============================================================================
# SECTION 2: LEAVE-ONE-OUT VALIDATION
# =============================================================================
# Masking is implemented by setting the diagonal of the reference matrix to NA.
# That is exactly equivalent to removing the target sample from the reference
# set - the target only ever appears in its own row and column - and it lets the
# whole validation run as vectorised matrix operations instead of one
# re-subsetting pass per sample.
# =============================================================================

run_leave_one_out <- function(meta, dist_matrix, label_matrix, p_name) {

  cat(paste0("  - ", p_name, ": "))

  present <- intersect(as.character(meta$short_name), rownames(dist_matrix))
  if (length(present) < 3) {
    cat("too few samples in this matrix; skipped.\n")
    return(NULL)
  }

  meta_p <- meta[match(present, as.character(meta$short_name)), ]

  D <- dist_matrix[present, present, drop = FALSE]
  diag(D) <- NA                                   # <- the leave-one-out step

  label_map <- data.frame(
    short_name           = meta_p$short_name,
    representative_label = meta_p$representative_label,
    stringsAsFactors     = FALSE
  )

  # Only samples whose BIN retains another member after masking can possibly
  # produce a correct call; the rest carry no information about accuracy.
  bin_sizes <- table(meta_p$representative_label)
  testable  <- meta_p$representative_label %in% names(bin_sizes)[bin_sizes > 1]

  # --- Sample-level nearest neighbour ------------------------------------
  best_idx   <- apply(D, 1, function(x) if (all(is.na(x))) NA_integer_ else which.min(x))
  best_score <- apply(D, 1, function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE))

  best_sample <- ifelse(is.na(best_idx), NA_character_, present[best_idx])
  best_label  <- meta_p$representative_label[match(best_sample, as.character(meta_p$short_name))]

  # --- Label-level ranking ----------------------------------------------
  V <- aggregate_to_variety(D, label_map, fun = "median")

  rank_two <- t(apply(V, 1, function(x) {
    if (all(is.na(x))) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
    ord <- order(x, na.last = NA)
    d1  <- x[ord[1]]
    d2  <- if (length(ord) > 1) x[ord[2]] else NA_real_
    c(ord[1], d1, if (length(ord) > 1) ord[2] else NA_real_, d2)
  }))

  lab_names   <- colnames(V)
  best_lab_v  <- ifelse(is.na(rank_two[, 1]), NA_character_, lab_names[rank_two[, 1]])
  second_lab  <- ifelse(is.na(rank_two[, 3]), NA_character_, lab_names[rank_two[, 3]])
  d1_v        <- rank_two[, 2]
  d2_v        <- rank_two[, 4]

  # --- Separation, normalised by how different the two bins actually are --
  D_between <- rep(NA_real_, length(present))
  if (!is.null(label_matrix)) {
    ok <- !is.na(best_lab_v) & !is.na(second_lab) &
          best_lab_v %in% rownames(label_matrix) &
          second_lab %in% colnames(label_matrix)
    if (any(ok)) {
      D_between[ok] <- label_matrix[cbind(best_lab_v[ok], second_lab[ok])]
    }
  }

  separation <- ifelse(!is.na(D_between) & D_between > 0,
                       (d2_v - d1_v) / D_between, NA_real_)

  out <- data.frame(
    short_name                    = present,
    True_Variety                  = meta_p$reference_variety,
    True_Label                    = meta_p$representative_label,
    Testable                      = testable,
    Assigned_Representative_Label = best_label,
    Best_Match_Score              = best_score,
    Label_Best                    = best_lab_v,
    Label_Best_Score              = d1_v,
    Label_Second                  = second_lab,
    Label_Second_Score            = d2_v,
    Between_Label_Distance        = D_between,
    Separation                    = pmin(pmax(separation, 0), 1),
    Pipeline                      = p_name,
    stringsAsFactors              = FALSE
  ) %>%
    mutate(
      Correct_Sample_Level = !is.na(Assigned_Representative_Label) &
                             Assigned_Representative_Label == True_Label,
      Correct_Label_Level  = !is.na(Label_Best) & Label_Best == True_Label
    )

  cat(paste0(sum(out$Testable), " testable samples, ",
             round(100 * mean(out$Correct_Label_Level[out$Testable], na.rm = TRUE), 1),
             "% correct at bin level.\n"))

  out
}


# =============================================================================
# SECTION 3: SCALE CONSTANTS
# =============================================================================
# d0        : the replicate floor - what "as close as it gets" looks like
# s0        : robust spread of that floor, for expressing a distance in
#             replicate-noise units
# d_between : what "an unrelated variety" looks like
#
# Together these anchor Match_Quality in script 04 on a 0-1 scale that means the
# same thing for Nei, IBS, Allele Fraction and any external metric.
# =============================================================================

compute_scale_constants <- function(meta, matrices, label_matrices) {

  cat("\n--- Step 4: Deriving per-metric scale constants ---\n")

  rows <- list()

  for (p_name in names(matrices)) {

    D <- matrices[[p_name]]
    present <- intersect(as.character(meta$short_name), rownames(D))
    if (length(present) < 3) next

    meta_p <- meta[match(present, as.character(meta$short_name)), ]
    D <- D[present, present, drop = FALSE]

    long <- reshape2::melt(D, varnames = c("s1", "s2"), value.name = "distance") %>%
      mutate(s1 = as.character(s1), s2 = as.character(s2)) %>%
      filter(s1 < s2, !is.na(distance)) %>%
      mutate(
        lab1 = meta_p$representative_label[match(s1, as.character(meta_p$short_name))],
        lab2 = meta_p$representative_label[match(s2, as.character(meta_p$short_name))]
      )

    within  <- long$distance[long$lab1 == long$lab2]
    between <- long$distance[long$lab1 != long$lab2]

    rows[[p_name]] <- data.frame(
      Pipeline          = p_name,
      d0_replicate_floor = if (length(within)  > 0) median(within,  na.rm = TRUE) else NA_real_,
      s0_replicate_mad   = if (length(within)  > 0) mad(within,     na.rm = TRUE) else NA_real_,
      d_between_typical  = if (length(between) > 0) median(between, na.rm = TRUE) else NA_real_,
      n_within_pairs     = length(within),
      n_between_pairs    = length(between),
      stringsAsFactors   = FALSE
    )
  }

  constants <- bind_rows(rows)

  if (nrow(constants) > 0) {
    for (i in seq_len(nrow(constants))) {
      cat(paste0("  - ", constants$Pipeline[i],
                 ": d0 = ", round(constants$d0_replicate_floor[i], 4),
                 " | s0 = ", round(constants$s0_replicate_mad[i], 4),
                 " | d_between = ", round(constants$d_between_typical[i], 4), "\n"))
    }
  }

  constants
}


# =============================================================================
# SECTION 4: THRESHOLD CALIBRATION
# =============================================================================
# For a candidate threshold t:
#   FNR = fraction of CORRECT calls whose distance exceeds t   (true match lost)
#   FPR = fraction of INCORRECT calls whose distance is <= t   (wrong match kept)
#
# This is what replaces "median" and "permissive" as a defensible basis for the
# threshold. Both keywords are still produced, for continuity.
# =============================================================================

calibrate_thresholds <- function(validation_df, n_grid = 200) {

  cat("\n--- Step 5: Calibrating thresholds against known truth ---\n")

  rows <- list()

  for (p_name in unique(validation_df$Pipeline)) {

    v <- validation_df %>%
      filter(Pipeline == p_name, Testable, !is.na(Label_Best_Score))

    if (nrow(v) < 5) next

    correct   <- v$Label_Best_Score[v$Correct_Label_Level]
    incorrect <- v$Label_Best_Score[!v$Correct_Label_Level]

    grid <- seq(
      from       = min(v$Label_Best_Score, na.rm = TRUE),
      to         = max(v$Label_Best_Score, na.rm = TRUE),
      length.out = n_grid
    )

    rows[[p_name]] <- data.frame(
      Pipeline      = p_name,
      Threshold     = grid,
      FNR           = if (length(correct) > 0) {
                        vapply(grid, function(t) mean(correct > t), numeric(1))
                      } else NA_real_,
      FPR           = if (length(incorrect) > 0) {
                        vapply(grid, function(t) mean(incorrect <= t), numeric(1))
                      } else NA_real_,
      N_Correct     = length(correct),
      N_Incorrect   = length(incorrect),
      stringsAsFactors = FALSE
    )
  }

  calib <- bind_rows(rows)
  if (nrow(calib) == 0) return(list(curve = calib, picks = data.frame()))

  calib$Youden <- (1 - calib$FNR) - ifelse(is.na(calib$FPR), 0, calib$FPR)

  picks <- calib %>%
    group_by(Pipeline) %>%
    summarise(
      Threshold_at_5pct_FNR = {
        ok <- Threshold[!is.na(FNR) & FNR <= 0.05]
        if (length(ok) > 0) min(ok) else NA_real_
      },
      Threshold_at_10pct_FNR = {
        ok <- Threshold[!is.na(FNR) & FNR <= 0.10]
        if (length(ok) > 0) min(ok) else NA_real_
      },
      Threshold_Best_Youden = {
        if (all(is.na(Youden))) NA_real_ else Threshold[which.max(Youden)]
      },
      N_Correct   = first(N_Correct),
      N_Incorrect = first(N_Incorrect),
      .groups = "drop"
    )

  for (i in seq_len(nrow(picks))) {
    cat(paste0("  - ", picks$Pipeline[i],
               ": 5% FNR at ", round(picks$Threshold_at_5pct_FNR[i], 4),
               " | best Youden at ", round(picks$Threshold_Best_Youden[i], 4),
               "  (", picks$N_Correct[i], " correct / ",
               picks$N_Incorrect[i], " incorrect calls)\n"))
  }

  list(curve = calib, picks = picks)
}


# =============================================================================
# SECTION 5: REPORTING
# =============================================================================

generate_validation_report <- function(validation_df, calib, quantile_val, output_dir) {

  cat("\n--- Step 6: Generating threshold recommendation report ---\n")

  # Stage 1: median per variety (retained exactly as before)
  per_variety <- validation_df %>%
    group_by(Pipeline, True_Variety) %>%
    summarise(median_score = median(Best_Match_Score, na.rm = TRUE), .groups = "drop")

  # Stage 2: final thresholds
  final_thresholds <- per_variety %>%
    group_by(Pipeline) %>%
    summarise(
      Typical_Threshold_Median = median(median_score, na.rm = TRUE),
      Permissive_Threshold_Percentile = quantile(median_score, quantile_val,
                                                na.rm = TRUE, names = FALSE),
      .groups = "drop"
    )

  # --- Plot (styling unchanged) ------------------------------------------
  pdf_path <- file.path(output_dir, "Manual_Threshold_Suggestions.pdf")
  pdf(pdf_path, width = 12, height = 7)

  p <- ggplot(validation_df, aes(x = Best_Match_Score)) +
    geom_density(fill = "#0072B2", alpha = 0.7) +
    facet_wrap(~Pipeline, scales = "free") +
    geom_vline(data = final_thresholds, aes(xintercept = Typical_Threshold_Median, color = "Median"),
               linetype = "dashed", linewidth = 1) +
    geom_vline(data = final_thresholds, aes(xintercept = Permissive_Threshold_Percentile, color = "Percentile"),
               linetype = "dashed", linewidth = 1) +
    scale_color_manual(name = "Thresholds", values = c("Median" = "blue", "Percentile" = "red")) +
    labs(title = "Distribution of Reference Distances", x = "Best Match Score", y = "Density") +
    theme_bw() + theme(legend.position = "bottom")

  print(p)
  dev.off()

  # --- Calibration plot (new, same house style) -------------------------
  if (nrow(calib$curve) > 0) {

    curve_long <- calib$curve %>%
      select(Pipeline, Threshold, FNR, FPR) %>%
      pivot_longer(cols = c("FNR", "FPR"), names_to = "Rate", values_to = "Value")

    p_cal <- ggplot(curve_long, aes(x = Threshold, y = Value, colour = Rate)) +
      geom_line(linewidth = 1) +
      facet_wrap(~Pipeline, scales = "free_x") +
      geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey40") +
      scale_colour_manual(
        name = "Error rate",
        values = c("FNR" = "#0072B2", "FPR" = "#D55E00")
      ) +
      labs(
        title = "Threshold calibration from leave-one-out validation",
        subtitle = paste("FNR: true matches rejected.  FPR: wrong matches accepted.",
                         "Dotted line marks 5%."),
        x = "Candidate threshold", y = "Rate"
      ) +
      theme_bw() + theme(legend.position = "bottom")

    ggsave(file.path(output_dir, "Plot_Threshold_Calibration.pdf"),
           p_cal, width = 12, height = 7)

    write.csv(calib$curve, file.path(output_dir, "Threshold_Calibration.csv"), row.names = FALSE)
  }

  # --- Threshold_Suggestions.csv (cache sentinel: filename must not change) --
  n_reps <- nrow(validation_df) / max(1, length(unique(validation_df$Pipeline)))

  n_excluded <- validation_df %>%
    filter(Pipeline == validation_df$Pipeline[1], !Testable) %>%
    nrow()

  rec_summary <- final_thresholds %>%
    left_join(calib$picks, by = "Pipeline") %>%
    mutate(
      Notes = paste0(
        "Leave-one-out over ", n_reps, " reference samples (",
        n_excluded, " not testable: their bin has no second member). ",
        "Technical replicates give an optimistic floor."
      )
    )

  write.csv(rec_summary, file.path(output_dir, "Threshold_Suggestions.csv"), row.names = FALSE)

  cat("Report saved.\n")
  rec_summary
}


# =============================================================================
# SECTION 6: MAIN EXECUTION WRAPPER
# =============================================================================

run_threshold_validation <- function(config) {

  cat("========================================================\n")
  cat("--- STEP 2: THRESHOLD VALIDATION ---\n")
  cat("========================================================\n\n")

  input_dir  <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  output_dir <- file.path(config$output_dir, "02_Threshold_Validation_Output")
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  config_path <- file.path(input_dir, "pipeline_config.rds")
  if (!file.exists(config_path)) stop("pipeline_config.rds not found. Run Step 1 first.")
  pipeline_conf <- readRDS(config_path)

  install_and_load_validation_packages()

  meta <- load_reference_metadata(input_dir, config$metadata_file, config$ref_names_with_reps)

  matrices       <- load_reference_matrices(input_dir, meta$short_name, config,
                                           pipeline_conf$run_af)
  label_matrices <- load_label_matrices(input_dir)

  # --- Leave-one-out ----------------------------------------------------
  cat("\n--- Step 3: Leave-one-out validation ---\n")

  validation_list <- lapply(names(matrices), function(p_name) {
    run_leave_one_out(meta, matrices[[p_name]], label_matrices[[p_name]], p_name)
  })

  validation_df <- bind_rows(validation_list[!sapply(validation_list, is.null)])

  if (nrow(validation_df) == 0) stop("Leave-one-out produced no results.")

  write.csv(validation_df, file.path(output_dir, "LOO_Validation_Detail.csv"), row.names = FALSE)

  # --- Scale constants --------------------------------------------------
  constants <- compute_scale_constants(meta, matrices, label_matrices)
  write.csv(constants, file.path(output_dir, "Metric_Scale_Constants.csv"), row.names = FALSE)

  # --- Calibration ------------------------------------------------------
  calib <- calibrate_thresholds(validation_df)

  # --- Separation calibration -------------------------------------------
  # The same LOO data tells us what a trustworthy best-vs-second margin looks
  # like, so the separation cutoff used in script 04 is measured rather than
  # chosen.
  sep_summary <- validation_df %>%
    filter(Testable, !is.na(Separation)) %>%
    group_by(Pipeline, Correct_Label_Level) %>%
    summarise(
      n              = n(),
      separation_p10 = quantile(Separation, 0.10, na.rm = TRUE, names = FALSE),
      separation_med = median(Separation, na.rm = TRUE),
      separation_p90 = quantile(Separation, 0.90, na.rm = TRUE, names = FALSE),
      .groups = "drop"
    )

  if (nrow(sep_summary) > 0) {
    write.csv(sep_summary, file.path(output_dir, "Separation_Calibration.csv"), row.names = FALSE)
    cat("\n  - Separation_Calibration.csv written (correct vs incorrect margins).\n")
  }

  # --- Reporting --------------------------------------------------------
  # 0.95 quantile retained for the "permissive" keyword.
  generate_validation_report(validation_df, calib, 0.95, output_dir)

  cat("\n--- STEP 2 COMPLETE ---\n")
}


# =============================================================================
# DEBUGGING / MANUAL RUN
# =============================================================================
if (FALSE) {
  if (!require("yaml")) install.packages("yaml")
  config <- yaml::read_yaml("config.yml")
  source("R/00_distance_functions.R")
  run_threshold_validation(config)
}
