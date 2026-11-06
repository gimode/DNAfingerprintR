# =============================================================================
# SCRIPT: 03_Score_Calculation.R
# =============================================================================
# Author: Bioinformatics Analyst
#
# Description:
# 1. Calculates within-sample allelic diversity for QA/QC of all samples.
# 2. Runs the assignment pipelines (IBS, Nei, AF, external) for farmer samples.
# 3. Aggregates farmer scores to representative-label level.
# 4. Generates the pre-classification diagnostic plot and a threshold decision
#    sheet for the manual review pause.
#
# WHAT CHANGED IN THIS ITERATION
# ------------------------------
# - All distances come from R/00_distance_functions.R. IBS runs on the
#   UN-IMPUTED genotype matrix; Allele Fraction differences allele FRACTIONS
#   rather than raw counts.
# - Heterozygosity is replaced by a depth-unbiased diversity estimator. The old
#   called-Ho column is retained under its original name for continuity.
# - Variety-level (bin-level) scores are emitted alongside the 1-NN scores.
#   Assignment to a single nearest reference SAMPLE let one poor replicate
#   capture a call and broke ties on column order.
# - A threshold decision sheet is written so the manual pause is informed by
#   error rates rather than by eye alone.
#
# SCALE CONSISTENCY NOTE
# ----------------------
# Every metric here is pair-local: the distance between two samples depends only
# on those two samples, with no panel-level normalisation. The
# reference-to-reference block of the matrices computed here is therefore
# identical to the reference-only matrices computed in script 01, which is what
# makes farmer scores directly comparable to reference-derived thresholds.
# =============================================================================


# =============================================================================
# SECTION 1: LIBRARIES & HELPER FUNCTIONS
# =============================================================================

install_and_load_scoring_packages <- function() {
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


# --- Helper: Load Data ---
load_phase1_data_for_scoring <- function(input_dir, metadata_file, rep_col = NULL) {
  cat("--- Step 1: Loading clean data from Phase 1 ---\n")

  genotypes_path   <- file.path(input_dir, "filtered_imputed_genotypes.csv")
  uncalled_path    <- file.path(input_dir, "filtered_genotypes_uncalled.csv")
  counts_path      <- file.path(input_dir, "filtered_raw_counts.csv")
  lookup_path      <- file.path(input_dir, "Reference_Set_Lookup_Table.csv")

  if (!file.exists(genotypes_path)) stop("Genotypes file missing. Run Script 01 first.")

  filtered_imputed_genotypes <- read_matrix_ids_as_character(genotypes_path)

  # The un-imputed matrix is what IBS uses. Mean imputation pulls every sample
  # toward the panel mean, which shrank IBS distances while the missingness
  # handling in Nei inflated them - so the two metrics disagreed for technical
  # rather than biological reasons, and the consensus logic read that as signal.
  if (file.exists(uncalled_path)) {
    filtered_genotypes_uncalled <- read_matrix_ids_as_character(uncalled_path)
  } else {
    warning("filtered_genotypes_uncalled.csv not found; falling back to the imputed matrix for IBS. Re-run step 1.")
    filtered_genotypes_uncalled <- filtered_imputed_genotypes
  }

  filtered_raw_counts <- read_csv_ids_as_character(counts_path, check.names = FALSE)
  ref_lookup_table    <- read_csv_ids_as_character(lookup_path)
  metadata            <- read_csv_ids_as_character(metadata_file)

  # Swap the reference column if specified in config
  if (!is.null(rep_col) && rep_col %in% colnames(metadata)) {
    metadata$reference <- metadata[[rep_col]]
  }

  filtered_snps    <- unique(filtered_raw_counts$MarkerName)
  filtered_samples <- colnames(filtered_raw_counts)[-1]

  filtered_raw_ref_counts <- filtered_raw_counts[seq(1, nrow(filtered_raw_counts), 2), -1]
  filtered_raw_alt_counts <- filtered_raw_counts[seq(2, nrow(filtered_raw_counts), 2), -1]

  rownames(filtered_raw_ref_counts) <- filtered_snps
  rownames(filtered_raw_alt_counts) <- filtered_snps
  colnames(filtered_raw_ref_counts) <- filtered_samples
  colnames(filtered_raw_alt_counts) <- filtered_samples

  references_meta <- metadata %>%
    filter(reference != "None", short_name %in% filtered_samples) %>%
    mutate(short_name = as.character(short_name)) %>%
    select(short_name, reference_variety = reference) %>%
    left_join(ref_lookup_table, by = "reference_variety") %>%
    mutate(representative_label = coalesce(representative_label, reference_variety))

  synonym_map <- ref_lookup_table %>%
    group_by(representative_label) %>%
    summarise(reference_synonyms = paste(sort(unique(reference_variety)), collapse = " | "),
              .groups = "drop")

  all_sample_names    <- as.character(metadata$short_name[metadata$short_name %in% filtered_samples])
  ref_sample_names    <- as.character(references_meta$short_name)
  farmer_sample_names <- setdiff(all_sample_names, ref_sample_names)

  cat(paste0("  - Data loaded: ", length(ref_sample_names), " reference and ",
             length(farmer_sample_names), " farmer samples.\n"))

  return(list(
    references_meta             = references_meta,
    synonym_map                 = synonym_map,
    filtered_imputed_genotypes  = filtered_imputed_genotypes,
    filtered_genotypes_uncalled = filtered_genotypes_uncalled,
    filtered_raw_ref_counts     = filtered_raw_ref_counts,
    filtered_raw_alt_counts     = filtered_raw_alt_counts,
    all_sample_names            = all_sample_names,
    ref_sample_names            = ref_sample_names,
    farmer_sample_names         = farmer_sample_names,
    label_map                   = references_meta %>%
                                    select(short_name, representative_label)
  ))
}


# --- Helper: Calculate Scores (1-NN, retained unchanged) ---
calculate_scores_simplified <- function(dissimilarity_vector, ref_info_df, synonym_map_df) {

  valid_scores <- dissimilarity_vector[!is.na(dissimilarity_vector)]
  if (length(valid_scores) == 0) {
    return(data.frame(
      Assigned_Representative_Label = NA,
      Reference_Synonyms = NA,
      Best_Match_Variety = NA,
      Best_Match_Score = NA
    ))
  }

  sorted_scores <- sort(valid_scores)
  s1 <- sorted_scores[1]
  best_match_short_name <- names(sorted_scores)[1]

  best_match_info <- ref_info_df %>% filter(short_name == best_match_short_name)
  final_info <- best_match_info %>% left_join(synonym_map_df, by = "representative_label")

  return(data.frame(
    Assigned_Representative_Label = final_info$representative_label,
    Reference_Synonyms = final_info$reference_synonyms,
    Best_Match_Variety = final_info$reference_variety,
    Best_Match_Score = s1
  ))
}


# --- Helper: Save Matrix ---
save_long_format_matrix <- function(matrix_to_save, file_path, row_name, col_name, value_name,
                                    ref_info_df, synonym_map_df) {

  if (nrow(matrix_to_save) == 0 || ncol(matrix_to_save) == 0) {
    cat(paste("  - Warning: Matrix is empty. Skipping save for:", file_path, "\n"))
    return(NULL)
  }

  ref_lookup <- ref_info_df %>%
    select(!!sym(col_name) := short_name, Representative_Label = representative_label) %>%
    distinct() %>%
    left_join(synonym_map_df, by = c("Representative_Label" = "representative_label"))

  long_data <- as.data.frame(matrix_to_save) %>%
    rownames_to_column(var = row_name) %>%
    pivot_longer(cols = -!!sym(row_name), names_to = col_name, values_to = value_name) %>%
    left_join(ref_lookup, by = col_name)

  write.csv(long_data, file_path, row.names = FALSE)
  cat(paste("  - Intermediate long-format matrix saved to:", file_path, "\n"))
}


# --- Helper: Save bin-level scores -----------------------------------------
# This is the file script 04 consumes for best / second-best. Aggregating to the
# bin with a MEDIAN across its reference samples is robust to one bad replicate,
# and the bin is the unit that classification actually reports.
save_variety_level_scores <- function(farmer_vs_ref, label_map, file_path, agg_fun = "median") {

  if (nrow(farmer_vs_ref) == 0 || ncol(farmer_vs_ref) == 0) return(NULL)

  V <- aggregate_to_variety(farmer_vs_ref, label_map, fun = agg_fun)
  reps <- label_replicate_counts(label_map)

  long <- as.data.frame(V) %>%
    rownames_to_column(var = "Farmer_Sample_ID") %>%
    pivot_longer(cols = -Farmer_Sample_ID,
                 names_to = "Representative_Label", values_to = "Distance") %>%
    left_join(reps, by = c("Representative_Label" = "representative_label"))

  write.csv(long, file_path, row.names = FALSE)
  cat(paste("  - Bin-level scores saved to:", file_path, "\n"))

  V
}


# =============================================================================
# SECTION 2: ASSIGNMENT PIPELINES
# =============================================================================

# --- Shared tail: 1-NN scores, long matrix, bin-level scores ---------------
finish_pipeline <- function(farmer_vs_ref, data_list, output_dir, p_name,
                            value_name, agg_fun) {

  save_long_format_matrix(
    farmer_vs_ref,
    file.path(output_dir, paste0("Intermediate_Matrix_", p_name, ".csv")),
    "Farmer_Sample_ID", "Reference_Sample_ID", value_name,
    data_list$references_meta, data_list$synonym_map
  )

  save_variety_level_scores(
    farmer_vs_ref,
    data_list$label_map,
    file.path(output_dir, paste0("Variety_Level_Scores_", p_name, ".csv")),
    agg_fun = agg_fun
  )

  results <- do.call(rbind, apply(
    farmer_vs_ref, 1, calculate_scores_simplified,
    ref_info_df = data_list$references_meta, synonym_map_df = data_list$synonym_map
  ))
  results$Farmer_Sample_ID <- rownames(results)

  results
}


# --- Pipeline: IBS ---
run_ibs_pipeline <- function(data_list, output_dir, config) {
  cat("\n--- Running IBS Pipeline ---\n")

  dcfg <- config$distance %||% list()

  ibs_matrix <- calc_ibs_distance(
    data_list$filtered_genotypes_uncalled,
    work_dir         = output_dir,
    min_overlap_frac = dcfg$min_pair_overlap %||% 0.3,
    sample_ids       = data_list$all_sample_names
  )

  farmer_vs_ref <- ibs_matrix[data_list$farmer_sample_names,
                              data_list$ref_sample_names, drop = FALSE]

  finish_pipeline(farmer_vs_ref, data_list, output_dir, "IBS", "IBS_Distance",
                  (config$assignment %||% list())$variety_aggregation %||% "median")
}


# --- Pipeline: Nei ---
run_nei_pipeline <- function(data_list, output_dir, config) {
  cat("\n--- Running Nei's Distance Pipeline ---\n")

  dcfg <- config$distance %||% list()

  nei_matrix <- calc_nei_distance(
    data_list$filtered_raw_ref_counts,
    data_list$filtered_raw_alt_counts,
    min_overlap_frac = dcfg$min_pair_overlap %||% 0.3
  )

  farmer_vs_ref <- nei_matrix[data_list$farmer_sample_names,
                              data_list$ref_sample_names, drop = FALSE]

  finish_pipeline(farmer_vs_ref, data_list, output_dir, "Nei", "Nei_Distance",
                  (config$assignment %||% list())$variety_aggregation %||% "median")
}


# --- Pipeline: Allele Fraction ---
run_af_pipeline <- function(data_list, output_dir, config) {
  cat("\n--- Running Allele Fraction Pipeline ---\n")

  dcfg <- config$distance %||% list()

  p_mat <- allele_fraction_matrix(
    data_list$filtered_raw_ref_counts,
    data_list$filtered_raw_alt_counts,
    min_depth = dcfg$af_min_depth %||% 5,
    shrink    = isTRUE(dcfg$af_shrinkage)
  )

  farmer_vs_ref <- calc_af_distance(
    p_mat,
    cols_a           = data_list$farmer_sample_names,
    cols_b           = data_list$ref_sample_names,
    min_overlap_frac = dcfg$min_pair_overlap %||% 0.3
  )

  finish_pipeline(farmer_vs_ref, data_list, output_dir, "Allele_Fraction", "AF_Distance",
                  (config$assignment %||% list())$variety_aggregation %||% "median")
}


# --- Pipeline: External ---
# Behaviour is unchanged: any data/external_*.csv supplying a farmer-by-
# reference distance is ingested and scored exactly as before. Bin-level scores
# are now produced for it too, so external pipelines participate fully in the
# consensus. A reference-by-reference block, if the file happens to contain one,
# is harvested separately in script 01; its absence is not an error and only
# leaves the geometry columns empty for that pipeline.
run_external_pipelines <- function(data_list, output_dir, file_pattern, config) {
  cat("\n--- Scanning for External Pipelines ---\n")
  external_files <- Sys.glob(file_pattern)
  all_ext_results <- list()

  if (length(external_files) == 0) {
    cat("  - No external files found.\n")
    return(all_ext_results)
  }

  agg_fun <- (config$assignment %||% list())$variety_aggregation %||% "median"

  for (file_path in external_files) {

    pipeline_name <- sub("\\.csv$", "", basename(file_path))
    pipeline_name <- sub("^external_", "", pipeline_name)
    cat(paste("  - Processing External:", pipeline_name, "...\n"))

    ext_data <- read_csv_ids_as_character(file_path)

    score_col_idx <- grep("(_score$)|(^distance$)", colnames(ext_data))
    if (length(score_col_idx) != 1) {
      cat(paste0("      SKIPPED: expected exactly one column matching '_score$' or ",
                 "'^distance$', found ", length(score_col_idx), ". Columns are: ",
                 paste(colnames(ext_data), collapse = ", "), "\n"))
      next
    }
    colnames(ext_data)[score_col_idx] <- "distance"

    if (!all(c("short_name_sample", "short_name_reference") %in% colnames(ext_data))) {
      cat("      SKIPPED: needs columns 'short_name_sample' and 'short_name_reference'.\n")
      next
    }

    ext_matrix <- ext_data %>%
      select(sample1 = short_name_sample, sample2 = short_name_reference, distance) %>%
      filter(sample1 %in% data_list$farmer_sample_names,
             sample2 %in% data_list$ref_sample_names) %>%
      pivot_wider(names_from = sample2, values_from = distance)

    if (nrow(ext_matrix) == 0) {
      cat("      SKIPPED: no farmer-by-reference pairs matched the current sample set.\n")
      next
    }

    farmer_vs_ref_ext <- as.matrix(ext_matrix[, -1])
    rownames(farmer_vs_ref_ext) <- ext_matrix$sample1

    res_ext <- finish_pipeline(
      farmer_vs_ref_ext, data_list, output_dir, pipeline_name, "Distance", agg_fun
    )

    write.csv(res_ext, file.path(output_dir, paste0("Raw_Scores_", pipeline_name, ".csv")),
              row.names = FALSE)
    all_ext_results[[pipeline_name]] <- res_ext
  }

  all_ext_results
}


# =============================================================================
# SECTION 3: DIAGNOSTICS FOR THE MANUAL PAUSE
# =============================================================================

# --- Farmer vs reference distributions -------------------------------------
# Filename is a cache sentinel in Run_pipeline.R and must not change.
generate_distribution_plot <- function(scores_dir, thresholds_dir) {
  cat("\n  - Generating Farmer vs. Reference Distribution Plot...\n")

  raw_files <- Sys.glob(file.path(scores_dir, "Raw_Scores_*.csv"))
  if (length(raw_files) == 0) return(NULL)

  score_list <- lapply(raw_files, function(f) {
    p_name <- sub("^Raw_Scores_(.*)\\.csv$", "\\1", basename(f))
    read.csv(f) %>% select(Best_Match_Score) %>% mutate(Pipeline = p_name)
  })
  all_scores <- bind_rows(score_list)

  thresh_file <- file.path(thresholds_dir, "Threshold_Suggestions.csv")
  ref_thresh  <- if (file.exists(thresh_file)) read.csv(thresh_file) else data.frame()

  p <- ggplot(all_scores, aes(x = Best_Match_Score)) +
    geom_density(fill = "grey70", alpha = 0.5) +
    facet_wrap(~Pipeline, scales = "free") +
    theme_bw() +
    labs(
      title = "Farmer Sample Distance Distributions vs. Reference Baselines",
      subtitle = "Evaluate if the farmer distribution 'tail' extends past the reference threshold.",
      x = "Best Match Distance", y = "Density"
    )

  if (nrow(ref_thresh) > 0) {

    p <- p +
      geom_vline(data = ref_thresh,
                 aes(xintercept = Typical_Threshold_Median, color = "Median (Ref)"),
                 linetype = "dashed", linewidth = 1) +
      geom_vline(data = ref_thresh,
                 aes(xintercept = Permissive_Threshold_Percentile, color = "Permissive (Ref)"),
                 linetype = "dashed", linewidth = 1)

    # The calibrated candidates, when script 02 was able to derive them.
    cols <- c("Median (Ref)" = "blue", "Permissive (Ref)" = "red")

    if ("Threshold_at_5pct_FNR" %in% colnames(ref_thresh) &&
        any(!is.na(ref_thresh$Threshold_at_5pct_FNR))) {
      p <- p + geom_vline(data = ref_thresh,
                          aes(xintercept = Threshold_at_5pct_FNR, color = "5% FNR (Calibrated)"),
                          linetype = "dashed", linewidth = 1)
      cols <- c(cols, "5% FNR (Calibrated)" = "#009E73")
    }

    if ("Threshold_Best_Youden" %in% colnames(ref_thresh) &&
        any(!is.na(ref_thresh$Threshold_Best_Youden))) {
      p <- p + geom_vline(data = ref_thresh,
                          aes(xintercept = Threshold_Best_Youden, color = "Best Youden (Calibrated)"),
                          linetype = "dashed", linewidth = 1)
      cols <- c(cols, "Best Youden (Calibrated)" = "#E69F00")
    }

    p <- p + scale_color_manual(name = "Suggested\nThresholds", values = cols)
  }

  ggsave(file.path(scores_dir, "Farmer_vs_Reference_Distributions.pdf"), p, width = 10, height = 6)
  cat("    -> Plot saved successfully.\n")
}


# --- Threshold decision sheet ---------------------------------------------
# At the pause the analyst is choosing among candidate values. This turns "does
# this look right" into "this costs X% false negatives, Y% false positives, and
# passes Z% of farmer samples".
generate_threshold_decision_sheet <- function(scores_dir, thresholds_dir, signatures_path) {

  cat("\n  - Building threshold decision sheet...\n")

  sugg_file  <- file.path(thresholds_dir, "Threshold_Suggestions.csv")
  calib_file <- file.path(thresholds_dir, "Threshold_Calibration.csv")

  if (!file.exists(sugg_file)) {
    cat("    - Threshold_Suggestions.csv not found; skipping.\n")
    return(NULL)
  }

  sugg  <- read_csv_ids_as_character(sugg_file)
  calib <- if (file.exists(calib_file)) read_csv_ids_as_character(calib_file) else NULL

  sigs <- if (file.exists(signatures_path)) {
    read_csv_ids_as_character(signatures_path)
  } else {
    NULL
  }

  rows <- list()

  for (i in seq_len(nrow(sugg))) {

    p_name <- sugg$Pipeline[i]

    candidates <- list(
      "median"      = sugg$Typical_Threshold_Median[i],
      "permissive"  = sugg$Permissive_Threshold_Percentile[i]
    )

    if ("Threshold_at_5pct_FNR" %in% colnames(sugg)) {
      candidates[["calibrated_5pct_FNR"]] <- sugg$Threshold_at_5pct_FNR[i]
    }
    if ("Threshold_Best_Youden" %in% colnames(sugg)) {
      candidates[["calibrated_best_youden"]] <- sugg$Threshold_Best_Youden[i]
    }

    # The per-variety mode does not have one value, but its central tendency is
    # informative next to the global candidates.
    if (!is.null(sigs) && "threshold_variety" %in% colnames(sigs)) {
      tv <- sigs$threshold_variety[sigs$Pipeline == p_name]
      if (length(tv) > 0 && any(!is.na(tv))) {
        candidates[["per_variety (median of bins)"]] <- median(tv, na.rm = TRUE)
      }
    }

    # Farmer pass rate at each candidate, from the bin-level scores.
    bin_file <- file.path(scores_dir, paste0("Variety_Level_Scores_", p_name, ".csv"))
    farmer_best <- NULL
    if (file.exists(bin_file)) {
      farmer_best <- read_csv_ids_as_character(bin_file) %>%
        group_by(Farmer_Sample_ID) %>%
        summarise(best = min(Distance, na.rm = TRUE), .groups = "drop") %>%
        pull(best)
      farmer_best <- farmer_best[is.finite(farmer_best)]
    }

    for (nm in names(candidates)) {

      val <- candidates[[nm]]
      if (is.null(val) || is.na(val)) next

      fnr <- NA_real_; fpr <- NA_real_
      if (!is.null(calib)) {
        cc <- calib[calib$Pipeline == p_name, ]
        if (nrow(cc) > 0) {
          j   <- which.min(abs(cc$Threshold - val))
          fnr <- cc$FNR[j]
          fpr <- cc$FPR[j]
        }
      }

      rows[[length(rows) + 1]] <- data.frame(
        Pipeline           = p_name,
        Candidate          = nm,
        Threshold          = round(val, 5),
        Expected_FNR       = round(fnr, 3),
        Expected_FPR       = round(fpr, 3),
        Farmer_Pass_Rate   = if (is.null(farmer_best)) NA_real_ else
                               round(mean(farmer_best <= val), 3),
        N_Farmer_Samples   = if (is.null(farmer_best)) NA_integer_ else length(farmer_best),
        stringsAsFactors   = FALSE
      )
    }
  }

  if (length(rows) == 0) return(NULL)

  sheet <- bind_rows(rows) %>% arrange(Pipeline, Threshold)
  write.csv(sheet, file.path(scores_dir, "Threshold_Decision_Sheet.csv"), row.names = FALSE)

  cat("    -> Threshold_Decision_Sheet.csv written:\n\n")
  print(as.data.frame(sheet))
  cat("\n")

  sheet
}


# =============================================================================
# SECTION 4: MAIN EXECUTION WRAPPER
# =============================================================================

run_score_calculation <- function(config) {
  cat("\n========================================================\n")
  cat("--- STEP 3: SCORE CALCULATION & QA ---\n")
  cat("========================================================\n")

  input_dir  <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  thresh_dir <- file.path(config$output_dir, "02_Threshold_Validation_Output")
  output_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  config_path <- file.path(input_dir, "pipeline_config.rds")
  if (!file.exists(config_path)) stop("Run Step 1 first! pipeline_config.rds not found.")
  pipeline_conf <- readRDS(config_path)
  run_af        <- pipeline_conf$run_af
  data_format   <- pipeline_conf$data_format %||% config$data_format

  install_and_load_scoring_packages()
  phase1_data <- load_phase1_data_for_scoring(input_dir, config$metadata_file,
                                              config$ref_names_with_reps)

  ref_counts <- as.matrix(phase1_data$filtered_raw_ref_counts)
  alt_counts <- as.matrix(phase1_data$filtered_raw_alt_counts)

  # ---------------------------------------------------------------------------
  # 1. Within-sample allelic diversity for ALL samples
  # ---------------------------------------------------------------------------
  cat("\n--- Calculating within-sample allelic diversity ---\n")

  div_cfg       <- config$diversity %||% list()
  div_min_depth <- div_cfg$min_depth %||% 2

  # Numeric input carries exact allele fractions (0, 0.5, 1) rather than read
  # draws, so the plug-in 2p(1-p) is used instead of the two-read estimator.
  # That keeps both formats on the same 0-0.5 scale; see the long note in
  # 00_distance_functions.R for why the branch is necessary rather than tidy.
  exact_geno <- !is_count_data(data_format)

  if (exact_geno && div_min_depth > 2) {
    cat("  - Numeric input: depth floor is not applicable; using exact genotypes.\n")
    div_min_depth <- 2
  }

  diversity_df <- calc_within_sample_diversity(
    ref_counts, alt_counts,
    min_depth      = div_min_depth,
    exact_genotype = exact_geno
  )

  # Legacy called-Ho, retained under its original column name so any existing
  # downstream use keeps working. Documented as depth-confounded.
  legacy_af    <- ref_counts / (ref_counts + alt_counts)
  legacy_depth <- ref_counts + alt_counts
  legacy_min   <- if (is_count_data(data_format)) 5 else 1

  is_het   <- (legacy_af >= 0.2) & (legacy_af <= 0.8) & (legacy_depth >= legacy_min)
  is_valid <- legacy_depth >= legacy_min

  ho_counts  <- colSums(is_het,   na.rm = TRUE)
  valid_loci <- colSums(is_valid, na.rm = TRUE)

  qc_path <- file.path(input_dir, "Sample_QC_Metrics.csv")
  qc_df   <- if (file.exists(qc_path)) {
    read_csv_ids_as_character(qc_path)
  } else {
    assign_qc_flags(calc_sample_qc(ref_counts, alt_counts, data_format))
  }

  ho_df <- diversity_df %>%
    mutate(
      Heterozygosity_Ho = round(ifelse(valid_loci[Sample_ID] > 0,
                                       ho_counts[Sample_ID] / valid_loci[Sample_ID],
                                       NA_real_), 4),
      Valid_Loci_Count  = as.integer(valid_loci[Sample_ID]),
      Adjusted_Ho = round(Adjusted_Ho, 4)
    ) %>%
    left_join(qc_df, by = "Sample_ID")

  write.csv(ho_df, file.path(output_dir, "Sample_Heterozygosity.csv"), row.names = FALSE)
  cat("  - Diversity + QC written to Sample_Heterozygosity.csv\n")

  # ---------------------------------------------------------------------------
  # 2. Run Standard Pipelines
  # ---------------------------------------------------------------------------
  results_ibs <- run_ibs_pipeline(phase1_data, output_dir, config)
  write.csv(results_ibs, file.path(output_dir, "Raw_Scores_IBS.csv"), row.names = FALSE)

  results_nei <- run_nei_pipeline(phase1_data, output_dir, config)
  write.csv(results_nei, file.path(output_dir, "Raw_Scores_Nei.csv"), row.names = FALSE)

  if (run_af) {
    results_af <- run_af_pipeline(phase1_data, output_dir, config)
    write.csv(results_af, file.path(output_dir, "Raw_Scores_Allele_Fraction.csv"), row.names = FALSE)
  } else {
    cat("\n--- Skipping Allele Fraction Pipeline (Data format incompatible) ---\n")
  }

  # ---------------------------------------------------------------------------
  # 3. Run External Pipelines
  # ---------------------------------------------------------------------------
  external_pattern <- config$external_pattern %||% file.path("data", "external_*.csv")
  results_ext <- run_external_pipelines(phase1_data, output_dir, external_pattern, config)

  # ---------------------------------------------------------------------------
  # 4. Diagnostics for the manual review pause
  # ---------------------------------------------------------------------------
  generate_distribution_plot(output_dir, thresh_dir)
  generate_threshold_decision_sheet(
    output_dir, thresh_dir,
    file.path(input_dir, "Reference_Signatures.csv")
  )

  cat("\n--- STEP 3 COMPLETE ---\n")
}


# =============================================================================
# INTERACTIVE TESTING / DEBUGGING
# =============================================================================
if (FALSE) {
  if (!require("yaml")) install.packages("yaml")
  config <- yaml::read_yaml("config.yml")
  source("R/00_distance_functions.R")
  run_score_calculation(config)
}
