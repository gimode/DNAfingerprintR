# =============================================================================
# SCRIPT: 01_Reference_Characterization.R
# =============================================================================
# Author: Bioinformatics Analyst
#
# Description:
# 1. Loads genotype data (DArT counts or numeric 0/1/2) and standardises it.
# 2. Global QC with attrition tracking, PLUS per-sample QC (call rate, depth).
# 3. Genetic distances for the reference panel via R/00_distance_functions.R.
# 4. Curation: proposes synonym bins, scores each proposal on several
#    independent lines of evidence, and writes a breeder-reviewable decision
#    file. Interactive threshold sweeping is retained.
# 5. Reference signatures with SHRUNK and NEIGHBOUR-CAPPED per-variety
#    thresholds, plus a per-variety reference quality class.
#
# WHAT CHANGED IN THIS ITERATION
# ------------------------------
# - All distance formulae moved to 00_distance_functions.R (single definition).
# - IBS now runs on UN-IMPUTED genotypes; the imputed matrix is still written
#   for convenience but no distance uses it.
# - Reference matrices for EVERY metric are saved (previously only Nei), because
#   script 04 needs reference-to-reference distances for the separation geometry.
# - upper_confidence_limit is no longer used raw as a threshold. See
#   SECTION 6 for why a raw per-variety q90 is unsafe on an imperfect panel.
# - Synonym proposals are now evidence-scored and written to a decision file.
# =============================================================================


# =============================================================================
# SECTION 1: LIBRARIES & DATA PREPARATION
# =============================================================================

install_and_load_packages <- function() {
  cat("--- Loading packages ---\n")

  required_packages <- c(
    "tidyverse", "snpReady", "RColorBrewer",
    "ape", "dendextend", "reshape2",
    "SNPRelate", "ggplot2", "ggrepel"
  )

  for (pkg in required_packages) {
    if (!require(pkg, character.only = TRUE)) {

      # SNPRelate is a Bioconductor package and cannot be installed via
      # install.packages(). Route it through BiocManager so that a clean
      # machine can bootstrap this dependency (mirrors scripts 02 and 03).
      if (pkg == "SNPRelate") {
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
          install.packages("BiocManager")
        }
        BiocManager::install("SNPRelate")
        library(pkg, character.only = TRUE)
      } else {
        install.packages(pkg)
        library(pkg, character.only = TRUE)
      }
    }
  }
}


# --- Helper: Convert Numeric Scores to Synthetic Counts ---
numeric_to_synthetic_counts <- function(geno_mat, format_type) {

  # Initialize empty matrices with matching dimensions
  ref_mat <- matrix(
    0, nrow = nrow(geno_mat), ncol = ncol(geno_mat),
    dimnames = dimnames(geno_mat)
  )
  alt_mat <- matrix(
    0, nrow = nrow(geno_mat), ncol = ncol(geno_mat),
    dimnames = dimnames(geno_mat)
  )

  if (format_type == "numeric_standard") {
    # Logic: 0 = Ref/Ref, 1 = Het, 2 = Alt/Alt
    ref_mat[geno_mat == 0] <- 2; alt_mat[geno_mat == 0] <- 0
    ref_mat[geno_mat == 1] <- 1; alt_mat[geno_mat == 1] <- 1
    ref_mat[geno_mat == 2] <- 0; alt_mat[geno_mat == 2] <- 2

  } else if (format_type == "numeric_dart") {
    # Logic: 0 = Ref/Ref, 2 = Het, 1 = Alt/Alt
    ref_mat[geno_mat == 0] <- 2; alt_mat[geno_mat == 0] <- 0
    ref_mat[geno_mat == 2] <- 1; alt_mat[geno_mat == 2] <- 1
    ref_mat[geno_mat == 1] <- 0; alt_mat[geno_mat == 1] <- 2
  }

  # Preserve NAs
  ref_mat[is.na(geno_mat)] <- NA
  alt_mat[is.na(geno_mat)] <- NA

  return(list(ref = ref_mat, alt = alt_mat))
}


# --- Helper: Load Data & Standardize ---
load_and_prepare_data <- function(metadata_file, input_file, format, rep_column = NULL) {
  cat("--- Step 1: Loading and Standardizing Data ---\n")

  if (!file.exists(metadata_file)) stop("Metadata file missing.")
  if (!file.exists(input_file)) stop("Input file missing.")

  metadata <- read_csv_ids_as_character(metadata_file)

  # Validate replicate column exists
  if (!is.null(rep_column) && !(rep_column %in% colnames(metadata))) {
    stop(paste("ERROR: Column '", rep_column, "' specified in config for 'ref_names_with_reps' not found in metadata.", sep = ""))
  } else if (!is.null(rep_column)) {
    cat(paste("  - Validated '", rep_column, "' for downstream grouping.\n", sep = ""))
  } else if (!"reference" %in% colnames(metadata)) {
    stop("ERROR: No 'reference' column found, and 'ref_names_with_reps' not specified in config.")
  }

  # Duplicate sample names silently explode every downstream join, so fail loudly.
  dup_names <- metadata$short_name[duplicated(metadata$short_name)]
  if (length(dup_names) > 0) {
    stop(paste0("ERROR: duplicated 'short_name' values in metadata: ",
                paste(unique(dup_names), collapse = ", ")))
  }

  raw_input <- read.csv(input_file, header = TRUE, check.names = FALSE)
  run_af_pipeline <- FALSE

  if (format == "counts") {
    cat("  - Processing as DArT Counts format...\n")
    ref_counts <- raw_input[seq(1, nrow(raw_input), 2), -1]
    alt_counts <- raw_input[seq(2, nrow(raw_input), 2), -1]

    marker_names <- make.unique(as.character(raw_input[seq(1, nrow(raw_input), 2), 1]))
    rownames(ref_counts) <- marker_names
    rownames(alt_counts) <- marker_names

    run_af_pipeline <- TRUE

  } else if (format %in% c("numeric_standard", "numeric_dart")) {
    cat(paste("  - Processing as", format, "...\n"))
    marker_names <- make.unique(as.character(raw_input[, 1]))
    geno_mat <- as.matrix(raw_input[, -1])
    rownames(geno_mat) <- marker_names

    synthetic <- numeric_to_synthetic_counts(geno_mat, format)
    ref_counts <- synthetic$ref
    alt_counts <- synthetic$alt

    cat("  - NOTE: synthetic counts carry no read depth. The Allele Fraction\n")
    cat("          pipeline will be skipped and depth-based columns are NA.\n")

  } else {
    stop("Unknown DATA_FORMAT specified in config.")
  }

  return(list(
    metadata = metadata,
    ref_counts = as.matrix(ref_counts),
    alt_counts = as.matrix(alt_counts),
    run_af = run_af_pipeline
  ))
}


# =============================================================================
# SECTION 2: QUALITY CONTROL
# =============================================================================

# --- Genotype calling from allele fractions ---------------------------------
# Explicit cutpoints replace round(p_alt * 2). R's round() uses banker's
# rounding, so p_alt = 0.25 previously called hom-ref while p_alt = 0.75 called
# hom-alt - an asymmetric heterozygote window. Cutpoints are symmetric and
# self-documenting.
#
# geno_min_depth defaults to 0 (off) so existing behaviour is preserved. Raising
# it makes low-coverage loci uncalled rather than confidently called, which the
# pairwise-complete distances then handle correctly.
call_genotypes_from_counts <- function(ref_counts, alt_counts, geno_min_depth = 0) {

  depth <- locus_depth(ref_counts, alt_counts)
  p_alt <- as.matrix(alt_counts) / depth

  if (!is.null(geno_min_depth) && geno_min_depth > 1) {
    p_alt[!is.na(depth) & depth < geno_min_depth] <- NA
  }

  geno <- ifelse(is.na(p_alt), NA_real_,
          ifelse(p_alt < 0.25, 0,
          ifelse(p_alt > 0.75, 2, 1)))

  dimnames(geno) <- dimnames(as.matrix(ref_counts))
  geno
}


# --- Sequential attrition: WHICH filter removed the markers -----------------
# The before/after plot alone cannot answer "is this attrition safe", because
# the answer depends entirely on which filter did the removing. If MAF dominates,
# the markers were uninformative for this panel and heavy attrition is
# unremarkable. If the call-rate filter dominates, the assay had coverage
# problems and the retained set may be biased toward whichever material types
# genotyped well.
#
# snpReady does its filtering internally, so the stages are recomputed here from
# first principles on the same genotype matrix. That also gives a free check on
# snpReady's own semantics: if the recomputed retained count disagrees with what
# snpReady actually returned, the discrepancy is reported rather than hidden.
compute_qc_attrition <- function(genotypes, filtered_samples, filtered_snps,
                                 qc_call_rate, qc_maf, out_dir) {

  cat("\n  - Computing sequential attrition...\n")

  n_markers_in <- nrow(genotypes)
  n_samples_in <- ncol(genotypes)

  sample_call_rate <- colMeans(!is.na(genotypes))

  # Marker statistics are computed on the samples that SURVIVED the sweep,
  # because that is the set snpReady applies the marker filters to.
  surviving <- intersect(filtered_samples, colnames(genotypes))
  G <- genotypes[, surviving, drop = FALSE]

  marker_call_rate <- rowMeans(!is.na(G))
  pass_call_rate   <- marker_call_rate >= qc_call_rate

  allele_freq <- rowMeans(G, na.rm = TRUE) / 2
  minor_freq  <- pmin(allele_freq, 1 - allele_freq)
  pass_maf    <- !is.na(minor_freq) & minor_freq >= qc_maf

  n_after_cr  <- sum(pass_call_rate)
  n_after_maf <- sum(pass_call_rate & pass_maf)

  waterfall <- data.frame(
    Entity = c("Samples", "Samples",
               "Markers", "Markers", "Markers", "Markers"),
    Stage = c(
      "0. Input",
      paste0("1. Sample sweep (snpReady sweep.sample)"),
      "0. Input",
      "1. After sample sweep (unchanged)",
      paste0("2. Marker call rate >= ", qc_call_rate),
      paste0("3. MAF >= ", qc_maf)
    ),
    N_Remaining = c(
      n_samples_in, length(surviving),
      n_markers_in, n_markers_in, n_after_cr, n_after_maf
    ),
    stringsAsFactors = FALSE
  )

  waterfall$N_Removed_Here <- c(
    NA, n_samples_in - length(surviving),
    NA, 0, n_markers_in - n_after_cr, n_after_cr - n_after_maf
  )

  waterfall$Pct_Of_Input <- round(
    100 * waterfall$N_Remaining /
      ifelse(waterfall$Entity == "Samples", n_samples_in, n_markers_in), 1
  )

  write.csv(waterfall, file.path(out_dir, "QC_Attrition_Steps.csv"), row.names = FALSE)

  # --- Reconciliation against what snpReady actually returned --------------
  n_actual <- length(filtered_snps)
  if (abs(n_actual - n_after_maf) > 0) {
    cat(paste0("      NOTE: recomputed retention (", n_after_maf,
               ") differs from snpReady's (", n_actual,
               "). Check the sweep.sample / call.rate semantics in your snpReady version.\n"))
  }

  cat(paste0("      Markers: ", n_markers_in,
             "  -> call rate removed ", n_markers_in - n_after_cr,
             "  -> MAF removed ", n_after_cr - n_after_maf,
             "  -> retained ", n_actual,
             " (", round(100 * n_actual / n_markers_in, 1), "%)\n"))

  dominant <- if ((n_markers_in - n_after_cr) > (n_after_cr - n_after_maf)) {
    "the marker CALL-RATE filter"
  } else {
    "the MAF filter"
  }
  cat(paste0("      Dominant filter: ", dominant, ".\n"))

  # --- Sensitivity: what would other settings retain? ---------------------
  # Answers "what does raising the call rate actually cost me" without a re-run.
  cr_grid  <- sort(unique(c(0.50, 0.65, 0.70, 0.80, 0.85, 0.90, 0.95, qc_call_rate)))
  maf_grid <- sort(unique(c(0.00, 0.01, 0.02, 0.05, qc_maf)))

  sens <- expand.grid(call_rate = cr_grid, maf = maf_grid)
  sens$markers_retained <- mapply(function(cr, mf) {
    sum(marker_call_rate >= cr & !is.na(minor_freq) & minor_freq >= mf)
  }, sens$call_rate, sens$maf)
  sens$pct_of_input <- round(100 * sens$markers_retained / n_markers_in, 1)
  sens$is_current   <- sens$call_rate == qc_call_rate & sens$maf == qc_maf

  write.csv(sens, file.path(out_dir, "QC_Filter_Sensitivity.csv"), row.names = FALSE)

  # --- Plot: stepped marker attrition (house style) -----------------------
  marker_steps <- waterfall %>%
    filter(Entity == "Markers") %>%
    mutate(Stage = factor(Stage, levels = Stage))

  p_steps <- ggplot(marker_steps, aes(x = Stage, y = N_Remaining)) +
    geom_col(fill = "#56B4E9", width = 0.65) +
    geom_text(aes(label = N_Remaining), vjust = -0.5, size = 3.2) +
    geom_text(
      data = marker_steps %>% filter(!is.na(N_Removed_Here), N_Removed_Here > 0),
      aes(label = paste0("-", N_Removed_Here)),
      vjust = 1.6, colour = "#D55E00", size = 3.2
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_bw() +
    labs(
      title = "Marker attrition by filter stage",
      subtitle = paste0("Retained ", n_actual, " of ", n_markers_in,
                        " markers (", round(100 * n_actual / n_markers_in, 1),
                        "%). Dominant filter: ", dominant, "."),
      x = "", y = "Markers remaining"
    ) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))

  ggsave(file.path(out_dir, "Plot_QC_Attrition_Steps.pdf"), p_steps, width = 9, height = 6)

  # --- Plot: sample call-rate distribution, kept vs dropped ---------------
  # Shows at a glance whether the sample sweep is actually engaged.
  samp_df <- data.frame(
    Sample_ID = names(sample_call_rate),
    Call_Rate = as.numeric(sample_call_rate),
    Status    = ifelse(names(sample_call_rate) %in% surviving, "Retained", "Dropped"),
    stringsAsFactors = FALSE
  )

  p_samp <- ggplot(samp_df, aes(x = Call_Rate, fill = Status)) +
    geom_histogram(bins = 40, alpha = 0.85, position = "identity") +
    scale_fill_manual(values = c("Retained" = "#56B4E9", "Dropped" = "#D55E00")) +
    theme_bw() +
    labs(
      title = "Per-sample call rate before QC",
      subtitle = paste0(n_samples_in - length(surviving), " of ", n_samples_in,
                        " samples removed by the sample sweep"),
      x = "Call rate (pre-QC markers)", y = "Samples"
    )

  ggsave(file.path(out_dir, "Plot_QC_Sample_CallRate.pdf"), p_samp, width = 9, height = 5)

  waterfall
}


run_global_qc <- function(ref_mat, alt_mat, qc_call_rate, qc_sweep_sample, qc_maf,
                         out_dir, data_format, geno_min_depth = 0,
                         qc_flag_cfg = list()) {
  cat("\n--- Step 2: Performing global QC ---\n")

  # 1. Track initial dimensions
  n_snps_before    <- nrow(ref_mat)
  n_samples_before <- ncol(ref_mat)

  genotypes <- call_genotypes_from_counts(ref_mat, alt_mat, geno_min_depth)

  cat("  - Running snpReady for Quality Control...\n")
  geno_obj <- raw.data(
    data = t(genotypes),
    frame = "wide",
    base = FALSE,
    sweep.sample = qc_sweep_sample,
    call.rate = qc_call_rate,
    maf = qc_maf,
    imput = TRUE,
    imput.type = "mean",
    outfile = "012"
  )

  filtered_samples <- rownames(geno_obj$M.clean)
  filtered_snps    <- colnames(geno_obj$M.clean)

  # The UN-IMPUTED genotype matrix, on exactly the surviving dimensions.
  # This is what every IBS calculation uses from now on. Imputation shrinks
  # distances toward the panel mean, which biased IBS in the opposite direction
  # to Nei and manufactured cross-pipeline disagreement.
  geno_all <- t(genotypes)

  missing_samples <- setdiff(filtered_samples, rownames(geno_all))
  missing_snps    <- setdiff(filtered_snps,    colnames(geno_all))
  if (length(missing_samples) > 0 || length(missing_snps) > 0) {
    stop(paste0("ERROR: snpReady renamed samples or markers, so the un-imputed ",
                "matrix cannot be aligned. Unmatched samples: ",
                length(missing_samples), ", markers: ", length(missing_snps), "."))
  }

  geno_uncalled <- geno_all[filtered_samples, filtered_snps, drop = FALSE]

  cat(paste0("  - Un-imputed genotype matrix retained (",
             round(100 * mean(is.na(geno_uncalled)), 2), "% missing).\n"))

  # 2. Track final dimensions & save metrics
  qc_metrics <- data.frame(
    Metric = c("Samples", "Markers"),
    Before_QC = c(n_samples_before, n_snps_before),
    After_QC = c(length(filtered_samples), length(filtered_snps))
  ) %>%
    mutate(
      Retained_Percent = round((After_QC / Before_QC) * 100, 1),
      Dropped_Count = Before_QC - After_QC
    )

  write.csv(qc_metrics, file.path(out_dir, "QC_Metrics_Summary.csv"), row.names = FALSE)

  # Which filter actually removed the markers, and what other settings would cost.
  compute_qc_attrition(
    genotypes, filtered_samples, filtered_snps,
    qc_call_rate, qc_maf, out_dir
  )

  # 3. Generate Attrition Plot (styling unchanged)
  plot_data <- qc_metrics %>%
    pivot_longer(cols = c("Before_QC", "After_QC"), names_to = "Stage", values_to = "Count") %>%
    mutate(Stage = factor(Stage, levels = c("Before_QC", "After_QC")))

  p_qc <- ggplot(plot_data, aes(x = Stage, y = Count, fill = Stage)) +
    geom_bar(stat = "identity", width = 0.6) +
    facet_wrap(~Metric, scales = "free_y") +
    scale_fill_manual(values = c("Before_QC" = "#E69F00", "After_QC" = "#56B4E9")) +
    theme_bw() +
    labs(title = "QC Attrition Overview", y = "Count", x = "") +
    theme(legend.position = "none")

  ggsave(file.path(out_dir, "Plot_QC_Attrition.pdf"), p_qc, width = 8, height = 5)

  # 4. Per-sample QC, for ALL surviving samples (references and farmer alike).
  #    Written here so every later script can read one authoritative file.
  sample_qc <- calc_sample_qc(
    ref_mat[filtered_snps, filtered_samples, drop = FALSE],
    alt_mat[filtered_snps, filtered_samples, drop = FALSE],
    data_format
  ) %>%
    assign_qc_flags(
      min_call_rate_frac_of_median = qc_flag_cfg$min_call_rate_frac %||% 0.75,
      min_depth_frac_of_median     = qc_flag_cfg$min_depth_frac     %||% 0.40,
      min_loci_frac_of_median      = qc_flag_cfg$min_loci_frac      %||% 0.60
    )

  write.csv(sample_qc, file.path(out_dir, "Sample_QC_Metrics.csv"), row.names = FALSE)

  n_flagged <- sum(sample_qc$QC_Flag != "OK")
  cat(paste0("  - Per-sample QC written. ", n_flagged, " of ", nrow(sample_qc),
             " samples carry a QC flag.\n"))

  cat(paste("  - QC complete. Samples:", length(filtered_samples),
            "| Markers:", length(filtered_snps), "\n"))

  return(list(
    geno_obj         = geno_obj,
    geno_uncalled    = geno_uncalled,
    sample_qc        = sample_qc,
    filtered_samples = filtered_samples,
    filtered_snps    = filtered_snps
  ))
}


# =============================================================================
# SECTION 3: REFERENCE DISTANCE MATRICES
# =============================================================================

build_reference_matrices <- function(ref_counts, alt_counts, geno_uncalled,
                                     ref_names, out_dir, config, run_af) {

  cat("\n--- Step 3: Calculating reference distance matrices ---\n")

  dcfg <- config$distance
  min_overlap <- if (!is.null(dcfg$min_pair_overlap)) dcfg$min_pair_overlap else 0.3

  matrices <- list()

  matrices$Nei <- calc_nei_distance(
    ref_counts, alt_counts,
    min_overlap_frac = min_overlap
  )

  matrices$IBS <- calc_ibs_distance(
    geno_uncalled,
    work_dir         = out_dir,
    min_overlap_frac = min_overlap,
    sample_ids       = ref_names
  )

  if (run_af) {
    af_min_depth <- if (!is.null(dcfg$af_min_depth)) dcfg$af_min_depth else 5
    af_shrink    <- isTRUE(dcfg$af_shrinkage)

    p_ref <- allele_fraction_matrix(
      ref_counts, alt_counts,
      min_depth = af_min_depth,
      shrink    = af_shrink
    )

    matrices$Allele_Fraction <- calc_af_distance(
      p_ref, min_overlap_frac = min_overlap
    )
  } else {
    cat("    - Allele Fraction skipped (no read depth in this data format).\n")
  }

  # --- External pipelines: harvest a reference block if one is supplied ------
  # Absence is not an error. Without it, external pipelines keep working exactly
  # as before and only the separation/mixture columns are NA.
  ext_pattern <- if (!is.null(config$external_pattern)) {
    config$external_pattern
  } else {
    file.path("data", "external_*.csv")
  }

  ext_files <- Sys.glob(ext_pattern)
  if (length(ext_files) > 0) {
    cat("    - Scanning external files for reference-by-reference blocks...\n")
    for (f in ext_files) {
      p_name <- sub("^external_", "", sub("\\.csv$", "", basename(f)))
      ext_mat <- harvest_external_reference_matrix(f, ref_names)

      if (is.null(ext_mat)) {
        cat(paste0("      - ", p_name,
                   ": no reference block found (geometry columns will be NA).\n"))
      } else {
        matrices[[p_name]] <- ext_mat
        cat(paste0("      - ", p_name, ": harvested ", nrow(ext_mat),
                   " x ", ncol(ext_mat), " reference matrix.\n"))
      }
    }
  }

  matrices <- matrices[!sapply(matrices, is.null)]
  matrices
}


# =============================================================================
# SECTION 4: SYNONYM EVIDENCE
# =============================================================================
# Synonymy is treated as a HYPOTHESIS about a pair of named varieties, scored on
# several independent lines of evidence. The pipeline proposes and quantifies its
# own uncertainty; a breeder decides.
#
# The evidence, in rough order of how much weight it carries:
#
#  1. Separability AUC - probability that a random between-pair distance exceeds
#     a random within-pair distance. 0.5 = indistinguishable, 1.0 = cleanly
#     separated. Involves no distance threshold at all, and self-adjusts for
#     impurity: a diffuse variety needs a larger between-distance to be called
#     distinct.
#  2. Interleaving - do the two names alternate among the dendrogram tips
#     (synonym) or form two contiguous blocks (adjacent but distinct)?
#  3. R - mean distance to the proposed representative divided by mean distance
#     to the nearest OTHER group. Both are means in the same metric, so it is
#     dimensionless and comparable across metrics. R -> 1 means the candidate
#     synonym is as far away as a foreign variety.
#  4. Marker-bootstrap support - separates "genuinely indistinguishable" from
#     "indistinguishable because we have limited markers and missing data".
#  5. Merge-height ratio and monophyly - the dendrogram-native form of (1).
#  6. Name similarity - a PRIOR, never a decider. Reported separately so that
#     "indistinguishable AND near-identical names" can be told apart from
#     "indistinguishable with unrelated names" (possible mislabelling).
# =============================================================================

# --- Dendrogram helper: tip membership of every internal node ---------------
build_node_tips <- function(hc) {
  n_nodes   <- nrow(hc$merge)
  node_tips <- vector("list", n_nodes)

  for (k in seq_len(n_nodes)) {
    left  <- hc$merge[k, 1]
    right <- hc$merge[k, 2]

    tips_left  <- if (left  < 0) -left  else node_tips[[left]]
    tips_right <- if (right < 0) -right else node_tips[[right]]

    node_tips[[k]] <- c(tips_left, tips_right)
  }

  node_tips
}


# --- Height of the most recent common ancestor of a set of tips -------------
# hclust heights are non-decreasing, so the first node containing all the target
# tips is the MRCA.
mrca_info <- function(hc, node_tips, target_tips) {

  if (length(target_tips) < 2) {
    return(list(height = 0, monophyletic = TRUE))
  }

  for (k in seq_along(node_tips)) {
    if (all(target_tips %in% node_tips[[k]])) {
      return(list(
        height       = hc$height[k],
        monophyletic = setequal(node_tips[[k]], target_tips)
      ))
    }
  }

  list(height = max(hc$height), monophyletic = FALSE)
}


# --- Interleaving of two varieties in the dendrogram tip order --------------
# Take the subsequence of tips belonging to either variety and count label
# blocks. Two blocks means two clean adjacent groups (distinct). Many blocks
# means the two names alternate (synonym).
tip_interleaving <- function(tip_varieties, variety_a, variety_b) {

  idx <- which(tip_varieties %in% c(variety_a, variety_b))
  if (length(idx) < 3) return(list(blocks = NA_integer_, score = NA_real_))

  seq_labels <- tip_varieties[idx]
  blocks     <- 1 + sum(seq_labels[-1] != seq_labels[-length(seq_labels)])

  list(
    blocks = as.integer(blocks),
    score  = (blocks - 2) / max(length(seq_labels) - 2, 1)
  )
}


# --- How many contiguous runs does one variety occupy? ----------------------
# Used for the impurity flag, which is deliberately cut-height independent. Note
# that a variety interleaved with a GENUINE synonym legitimately shows 2 runs,
# which is why the impurity rule tests for more than two rather than more than
# one.
tip_run_count <- function(tip_varieties, variety) {
  idx <- which(tip_varieties == variety)
  if (length(idx) == 0) return(NA_integer_)
  as.integer(1 + sum(diff(idx) != 1))
}


# --- Bin-aware run count, for SPLIT proposals ------------------------------
# A variety broken up only by members of its OWN bin is not fragmented - it is
# interleaved with its synonyms, which is evidence FOR the merge, not evidence of
# a contaminated accession. Those tips are therefore removed before counting, so
# only interruptions by unrelated material raise a split proposal.
tip_run_count_excluding_bin <- function(tip_varieties, tip_bins, variety, bin) {

  keep <- (tip_varieties == variety) | (is.na(tip_bins) | tip_bins != bin)
  seq_v <- tip_varieties[keep]

  idx <- which(seq_v == variety)
  if (length(idx) == 0) return(NA_integer_)
  as.integer(1 + sum(diff(idx) != 1))
}


# --- Separability AUC via the Mann-Whitney statistic ------------------------
separability_auc <- function(within_vals, between_vals) {

  within_vals  <- within_vals[!is.na(within_vals)]
  between_vals <- between_vals[!is.na(between_vals)]

  if (length(within_vals) == 0 || length(between_vals) == 0) return(NA_real_)

  combined <- c(within_vals, between_vals)
  ranks    <- rank(combined)

  n_w <- length(within_vals)
  n_b <- length(between_vals)

  rank_sum_between <- sum(ranks[(n_w + 1):(n_w + n_b)])
  u_statistic      <- rank_sum_between - n_b * (n_b + 1) / 2

  u_statistic / (n_w * n_b)
}


# --- Normalised name similarity (a prior only) -----------------------------
name_similarity <- function(a, b) {
  norm <- function(x) tolower(gsub("[^a-z0-9]", "", tolower(x)))
  a2 <- norm(a); b2 <- norm(b)
  if (nchar(a2) == 0 || nchar(b2) == 0) return(NA_real_)
  1 - as.numeric(utils::adist(a2, b2)[1, 1]) / max(nchar(a2), nchar(b2))
}


# --- Marker-bootstrap stability of the nearest variety ---------------------
# For each replicate the markers are resampled with replacement, Nei is
# recomputed, and the nearest OTHER variety is recorded for each variety. The
# support for a candidate pair is the fraction of replicates in which the
# proposed representative remains the nearest variety.
#
# Deliberately computed at VARIETY level, not at cut-height level, so it is
# independent of the synonym threshold and needs computing only once even when
# the interactive loop sweeps the height.
bootstrap_nearest_variety_support <- function(ref_counts, alt_counts,
                                             sample_variety, n_boot,
                                             min_overlap_frac, seed = 42) {

  varieties <- sort(unique(sample_variety$reference))
  support   <- matrix(0, nrow = length(varieties), ncol = length(varieties),
                      dimnames = list(varieties, varieties))

  if (is.null(n_boot) || n_boot < 1) return(NULL)

  cat(paste0("  - Bootstrap support over ", n_boot, " marker resamples "))
  set.seed(seed)

  label_map <- data.frame(
    short_name           = sample_variety$short_name,
    representative_label = sample_variety$reference,
    stringsAsFactors     = FALSE
  )

  n_loci <- nrow(ref_counts)

  for (b in seq_len(n_boot)) {

    pick <- sample.int(n_loci, n_loci, replace = TRUE)

    d_boot <- calc_nei_distance(
      ref_counts[pick, , drop = FALSE],
      alt_counts[pick, , drop = FALSE],
      min_overlap_frac = min_overlap_frac,
      verbose          = FALSE
    )

    # Collapse to variety x variety, then find each variety's nearest other.
    v_mat <- aggregate_to_variety(d_boot, label_map, fun = "median")
    v_mat <- aggregate_to_variety(t(v_mat), label_map, fun = "median")

    for (v in rownames(v_mat)) {
      others <- setdiff(colnames(v_mat), v)
      vals   <- v_mat[v, others]
      if (all(is.na(vals))) next
      nearest <- others[which.min(vals)]
      support[v, nearest] <- support[v, nearest] + 1
    }

    if (b %% 10 == 0) cat(".")
  }

  cat(" done\n")
  support / n_boot
}


# --- Per-variety internal coherence ---------------------------------------
# A synonymy claim between two internally incoherent sets is uninterpretable, so
# such varieties are gated out of the merge proposals and flagged for review.
score_variety_purity <- function(melted_within, tip_varieties, cfg) {

  multiple <- if (!is.null(cfg$impurity_multiple)) cfg$impurity_multiple else 2.0

  per_variety <- melted_within %>%
    group_by(variety = reference1) %>%
    summarise(
      within_median = median(distance, na.rm = TRUE),
      n_pairs       = n(),
      .groups = "drop"
    )

  panel_median <- median(per_variety$within_median, na.rm = TRUE)

  per_variety %>%
    mutate(
      n_tip_runs      = vapply(variety, function(v) tip_run_count(tip_varieties, v),
                               FUN.VALUE = integer(1)),
      spread_ratio    = within_median / panel_median,
      is_impure       = (!is.na(spread_ratio) & spread_ratio > multiple) |
                        (!is.na(n_tip_runs) & n_tip_runs > 2)
    )
}


# =============================================================================
# SECTION 5: SYNONYM PROPOSALS, VERDICTS AND THE DECISION FILE
# =============================================================================

# --- Turn a cut height into a proposal ------------------------------------
propose_bins_at_height <- function(hc, meta, height) {

  clusters <- cutree(hc, h = height)

  cluster_map <- data.frame(
    short_name = names(clusters),
    cluster_id = as.integer(clusters),
    stringsAsFactors = FALSE
  ) %>%
    left_join(select(meta, short_name, reference), by = "short_name")

  # The representative of a bin is the modal reference name within it.
  representative_labels <- cluster_map %>%
    group_by(cluster_id) %>%
    summarise(representative_label = names(which.max(table(reference))), .groups = "drop")

  primary <- cluster_map %>%
    group_by(reference, cluster_id) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(reference) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(reference_variety = reference, primary_cluster_id = cluster_id)

  lookup <- primary %>%
    left_join(representative_labels, by = c("primary_cluster_id" = "cluster_id")) %>%
    select(reference_variety, representative_label)

  list(
    cluster_map           = cluster_map,
    representative_labels = representative_labels,
    lookup                = lookup
  )
}


# --- Score every proposed merge, and look for splits ----------------------
build_synonym_candidates <- function(proposal, nei_dist, meta, hc, node_tips,
                                     tip_varieties, purity, boot_support,
                                     other_matrices, cfg) {

  tip_index <- setNames(seq_len(nrow(meta)), meta$short_name)

  samples_of <- split(meta$short_name, meta$reference)

  # Pre-melt the reference matrix once.
  melted <- reshape2::melt(as.matrix(nei_dist),
                           varnames = c("s1", "s2"), value.name = "distance") %>%
    mutate(s1 = as.character(s1), s2 = as.character(s2)) %>%
    filter(s1 < s2) %>%
    mutate(
      v1 = meta$reference[match(s1, meta$short_name)],
      v2 = meta$reference[match(s2, meta$short_name)]
    )

  within_of <- function(v) melted$distance[melted$v1 == v & melted$v2 == v]
  between_of <- function(a, b) {
    melted$distance[(melted$v1 == a & melted$v2 == b) |
                    (melted$v1 == b & melted$v2 == a)]
  }

  # Distance from each variety to its nearest OTHER variety (variety level, so
  # it is independent of the current bin proposal).
  label_map_variety <- data.frame(
    short_name           = meta$short_name,
    representative_label = meta$reference,
    stringsAsFactors     = FALSE
  )
  v_mat <- aggregate_to_variety(as.matrix(nei_dist), label_map_variety, fun = "median")
  v_mat <- aggregate_to_variety(t(v_mat), label_map_variety, fun = "median")

  nearest_other <- vapply(rownames(v_mat), function(v) {
    others <- setdiff(colnames(v_mat), v)
    vals   <- v_mat[v, others]
    if (all(is.na(vals))) NA_real_ else min(vals, na.rm = TRUE)
  }, FUN.VALUE = numeric(1))

  merges <- proposal$lookup %>% filter(reference_variety != representative_label)

  rows <- list()

  for (i in seq_len(nrow(merges))) {

    syn <- merges$reference_variety[i]
    rep <- merges$representative_label[i]

    d_to_rep <- mean(between_of(syn, rep), na.rm = TRUE)
    nn       <- nearest_other[[syn]]

    il <- tip_interleaving(tip_varieties, syn, rep)

    tips_syn <- unname(tip_index[samples_of[[syn]]])
    tips_rep <- unname(tip_index[samples_of[[rep]]])

    m_syn  <- mrca_info(hc, node_tips, tips_syn)
    m_rep  <- mrca_info(hc, node_tips, tips_rep)
    m_both <- mrca_info(hc, node_tips, c(tips_syn, tips_rep))

    denom_height <- max(m_syn$height, m_rep$height)

    auc <- separability_auc(
      within_vals  = c(within_of(syn), within_of(rep)),
      between_vals = between_of(syn, rep)
    )

    # The same R statistic under every available metric, for cross-metric
    # agreement. Nei is the primary because curation clusters on it.
    r_by_metric <- list(Nei = if (is.finite(nn) && nn > 0) d_to_rep / nn else NA_real_)

    for (m_name in setdiff(names(other_matrices), "Nei")) {
      mm <- other_matrices[[m_name]]
      if (is.null(mm)) next

      s_syn <- intersect(samples_of[[syn]], rownames(mm))
      s_rep <- intersect(samples_of[[rep]], rownames(mm))
      if (length(s_syn) == 0 || length(s_rep) == 0) { r_by_metric[[m_name]] <- NA_real_; next }

      lm_v <- label_map_variety[label_map_variety$short_name %in% rownames(mm), ]
      vm   <- aggregate_to_variety(mm, lm_v, fun = "median")
      vm   <- aggregate_to_variety(t(vm), lm_v, fun = "median")

      if (!(syn %in% rownames(vm))) { r_by_metric[[m_name]] <- NA_real_; next }

      others  <- setdiff(colnames(vm), syn)
      nn_m    <- if (length(others) == 0) NA_real_ else min(vm[syn, others], na.rm = TRUE)
      d_rep_m <- mean(as.numeric(mm[s_syn, s_rep, drop = FALSE]), na.rm = TRUE)

      r_by_metric[[m_name]] <- if (is.finite(nn_m) && nn_m > 0) d_rep_m / nn_m else NA_real_
    }

    r_values   <- unlist(r_by_metric)
    r_core     <- mean(r_values[names(r_values) %in% c("Nei", "IBS")], na.rm = TRUE)
    n_agreeing <- sum(r_values < 0.80, na.rm = TRUE)

    support <- if (!is.null(boot_support) &&
                   syn %in% rownames(boot_support) &&
                   rep %in% colnames(boot_support)) {
      boot_support[syn, rep]
    } else {
      NA_real_
    }

    rows[[length(rows) + 1]] <- data.frame(
      Proposal_Type            = "MERGE",
      candidate_synonym        = syn,
      proposed_representative  = rep,
      n_samples_synonym        = length(samples_of[[syn]]),
      n_samples_representative = length(samples_of[[rep]]),
      R_consensus              = round(r_core, 3),
      R_Nei                    = round(r_by_metric$Nei %||% NA_real_, 3),
      R_IBS                    = round(r_by_metric$IBS %||% NA_real_, 3),
      R_Allele_Fraction        = round(r_by_metric$Allele_Fraction %||% NA_real_, 3),
      n_metrics_supporting     = n_agreeing,
      separability_auc         = round(auc, 3),
      dendrogram_blocks        = il$blocks,
      interleaving_score       = round(il$score, 3),
      merge_height_ratio       = round(ifelse(denom_height > 0,
                                              m_both$height / denom_height, NA_real_), 3),
      pair_monophyletic        = m_both$monophyletic,
      bootstrap_support        = round(support, 3),
      name_similarity          = round(name_similarity(syn, rep), 3),
      synonym_is_impure        = isTRUE(purity$is_impure[match(syn, purity$variety)]),
      representative_is_impure = isTRUE(purity$is_impure[match(rep, purity$variety)]),
      stringsAsFactors         = FALSE
    )
  }

  candidates <- if (length(rows) > 0) bind_rows(rows) else NULL

  # --- Split proposals ----------------------------------------------------
  # A named variety whose samples form several separated runs in the tree may be
  # a contaminated or mixed accession. On an imperfect panel this is at least as
  # valuable as merge detection.
  min_n_split <- if (!is.null(cfg$min_samples_for_split)) cfg$min_samples_for_split else 4

  # Bin membership per dendrogram tip, so interleaving with a variety's own
  # synonyms does not masquerade as fragmentation.
  tip_bins <- proposal$lookup$representative_label[
    match(tip_varieties, proposal$lookup$reference_variety)
  ]

  split_rows <- purity %>%
    left_join(
      data.frame(variety = names(samples_of),
                 n_samp  = lengths(samples_of),
                 stringsAsFactors = FALSE),
      by = "variety"
    ) %>%
    mutate(
      own_bin = proposal$lookup$representative_label[
        match(variety, proposal$lookup$reference_variety)
      ],
      runs_excluding_bin = mapply(
        function(v, b) tip_run_count_excluding_bin(tip_varieties, tip_bins, v, b),
        variety, own_bin
      )
    ) %>%
    filter(!is.na(runs_excluding_bin), runs_excluding_bin > 1, n_samp >= min_n_split)

  splits <- NULL
  if (nrow(split_rows) > 0) {
    splits <- data.frame(
      Proposal_Type            = "SPLIT",
      candidate_synonym        = split_rows$variety,
      proposed_representative  = NA_character_,
      n_samples_synonym        = split_rows$n_samp,
      n_samples_representative = NA_integer_,
      R_consensus              = NA_real_,
      R_Nei                    = NA_real_,
      R_IBS                    = NA_real_,
      R_Allele_Fraction        = NA_real_,
      n_metrics_supporting     = NA_integer_,
      separability_auc         = NA_real_,
      dendrogram_blocks        = as.integer(split_rows$runs_excluding_bin),
      interleaving_score       = NA_real_,
      merge_height_ratio       = NA_real_,
      pair_monophyletic        = FALSE,
      bootstrap_support        = NA_real_,
      name_similarity          = NA_real_,
      synonym_is_impure        = split_rows$is_impure,
      representative_is_impure = NA,
      stringsAsFactors         = FALSE
    )
  }

  bind_rows(candidates, splits)
}


# --- Verdict rules -------------------------------------------------------
# Order matters. The sample-size gate comes first because no amount of other
# evidence can rescue a claim resting on one or two samples.
assign_verdicts <- function(candidates, cfg) {

  if (is.null(candidates) || nrow(candidates) == 0) return(candidates)

  min_n     <- cfg$min_samples_for_verdict %||% 3
  il_strong <- cfg$interleaving_strong     %||% 0.25
  r_prob    <- cfg$R_probable              %||% 0.60
  r_amb     <- cfg$R_ambiguous             %||% 0.80
  r_dist    <- cfg$R_distinct              %||% 0.95

  verdict_for <- function(r) {

    if (identical(r$Proposal_Type, "SPLIT")) {
      return("SPLIT CANDIDATE - review accession")
    }

    if (!is.na(r$n_samples_synonym) && r$n_samples_synonym < min_n) {
      return("UNRESOLVED - too few samples")
    }

    both_impure <- isTRUE(r$synonym_is_impure) && isTRUE(r$representative_is_impure)
    interleaved <- !is.na(r$interleaving_score) && r$interleaving_score >= il_strong

    # Two incoherent sets that interleave are not "the same variety" - they are
    # a pool that cannot be resolved. Collapsing is practical, but the bin must
    # be labelled as a complex rather than as a named variety.
    if (both_impure && interleaved) return("UNRESOLVABLE COMPLEX - collapse as a complex")

    if (isTRUE(r$synonym_is_impure) || isTRUE(r$representative_is_impure)) {
      return("IMPURE - cannot judge")
    }

    if (interleaved) return("STRONG - interleaved")

    if (!is.na(r$interleaving_score) && r$interleaving_score > 0 &&
        !is.na(r$R_consensus) && r$R_consensus < 0.70) {
      return("STRONG - nested and close")
    }

    if (is.na(r$R_consensus)) return("UNRESOLVED - no distance evidence")

    if (r$R_consensus < r_prob) return("PROBABLE")
    if (r$R_consensus < r_amb)  return("AMBIGUOUS - breeder decides")
    if (r$R_consensus < r_dist) return("LIKELY DISTINCT")

    "DISTINCT - do not merge"
  }

  candidates$Verdict <- vapply(
    seq_len(nrow(candidates)),
    function(i) verdict_for(candidates[i, ]),
    FUN.VALUE = character(1)
  )

  candidates$Evidence_note <- with(candidates, ifelse(
    Proposal_Type == "SPLIT",
    "samples of this accession occupy several separated positions in the tree",
    ifelse(!is.na(interleaving_score) & interleaving_score >= 0.25,
           "samples of the two names alternate in the tree",
    ifelse(!is.na(interleaving_score) & interleaving_score > 0,
           "one name nested inside the other",
           "two adjacent but internally coherent blocks"))
  ))

  candidates$Breeder_Decision <- ""
  candidates$Breeder_Comment  <- ""

  candidates %>% arrange(Proposal_Type, R_consensus)
}


# --- Apply a breeder decision file ---------------------------------------
# Decisions override the cut-height proposal. MERGE and KEEP are honoured;
# transitive merges (A -> B, B -> C) are resolved to a fixed point.
apply_synonym_decisions <- function(proposal, decision_file) {

  lookup <- proposal$lookup

  if (is.null(decision_file) || !file.exists(decision_file)) {
    return(list(lookup = lookup, applied = 0))
  }

  dec <- read_csv_ids_as_character(decision_file)

  needed <- c("candidate_synonym", "proposed_representative", "Breeder_Decision")
  if (!all(needed %in% colnames(dec))) {
    warning(paste("Decision file lacks required columns; ignoring:", decision_file))
    return(list(lookup = lookup, applied = 0))
  }

  dec <- dec %>%
    mutate(Breeder_Decision = toupper(trimws(Breeder_Decision))) %>%
    filter(Breeder_Decision %in% c("MERGE", "KEEP"))

  if (nrow(dec) == 0) return(list(lookup = lookup, applied = 0))

  target <- setNames(lookup$representative_label, lookup$reference_variety)

  for (i in seq_len(nrow(dec))) {
    syn <- dec$candidate_synonym[i]
    if (!(syn %in% names(target))) next

    target[[syn]] <- if (dec$Breeder_Decision[i] == "MERGE") {
      dec$proposed_representative[i]
    } else {
      syn                      # KEEP: the variety represents itself
    }
  }

  # Resolve chains, with a hard iteration cap as a cycle guard.
  for (iteration in seq_len(20)) {
    moved <- FALSE
    for (v in names(target)) {
      t1 <- target[[v]]
      if (!is.na(t1) && t1 %in% names(target)) {
        t2 <- target[[t1]]
        if (!is.na(t2) && !identical(t2, t1) && !identical(t2, v)) {
          target[[v]] <- t2
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }

  lookup$representative_label <- unname(target[lookup$reference_variety])
  lookup$representative_label[is.na(lookup$representative_label)] <-
    lookup$reference_variety[is.na(lookup$representative_label)]

  list(lookup = lookup, applied = nrow(dec))
}


# --- Rebuild the bin bookkeeping from a final lookup ---------------------
# Downstream code expects cluster_map / representative_labels alongside the
# lookup, so they are regenerated from whichever lookup ends up being used.
finalise_curation <- function(proposal, final_lookup, hc, height) {

  cluster_map <- proposal$cluster_map %>%
    select(short_name, cluster_id, reference) %>%
    left_join(
      final_lookup %>% rename(reference = reference_variety),
      by = "reference"
    ) %>%
    mutate(representative_label = coalesce(representative_label, reference))

  # Bin identity is now the representative label, not the cutree cluster id.
  bin_ids <- setNames(seq_along(unique(cluster_map$representative_label)),
                      unique(cluster_map$representative_label))
  cluster_map$cluster_id <- as.integer(bin_ids[cluster_map$representative_label])

  representative_labels <- cluster_map %>%
    select(cluster_id, representative_label) %>%
    distinct()

  list(
    cluster_map           = cluster_map,
    representative_labels = representative_labels,
    final_lookup_table    = final_lookup,
    hclust_object         = hc,
    final_threshold       = height
  )
}


# --- Interactive curation (RETAINED) -------------------------------------
# The readline sweep over cut heights is preserved: on messy panels there is no
# substitute for looking. It now prints the verdict summary at each height so
# the decision is informed rather than purely visual.
#
# In a non-interactive session readline() returns "" immediately, which in the
# previous version produced an infinite loop. That is now guarded.
find_synonyms_interactively <- function(nei_dist, meta, thresh, evidence_fn) {

  cat("\n--- Step 4: Interactive Curation ---\n")
  cat("  > Strategy: Hierarchical Clustering (Complete Linkage)\n")

  hc <- hclust(as_hclust_safe_dist(nei_dist, "reference Nei matrix"),
               method = "complete")
  curr_thresh <- thresh

  if (!interactive()) {
    cat("  > Non-interactive session: accepting the configured threshold of ",
        curr_thresh, ".\n", sep = "")
    return(list(hc = hc, height = curr_thresh))
  }

  while (TRUE) {

    cat(paste0("\nTesting Threshold: ", curr_thresh, "\n"))

    proposal   <- propose_bins_at_height(hc, meta, curr_thresh)
    candidates <- evidence_fn(proposal, hc, curr_thresh)

    merges <- proposal$lookup %>% filter(reference_variety != representative_label)

    if (nrow(merges) > 0) {
      if (!is.null(candidates) && "Verdict" %in% colnames(candidates)) {
        print(as.data.frame(
          candidates %>%
            filter(Proposal_Type == "MERGE") %>%
            select(candidate_synonym, proposed_representative,
                   n_samples_synonym, R_consensus, interleaving_score, Verdict)
        ))
      } else {
        print(as.data.frame(merges))
      }
    } else {
      cat("No synonyms found.\n")
    }

    in_val <- readline("Enter 'y' (accept), 'q' (quit), or new threshold: ")

    if (tolower(in_val) == "y") return(list(hc = hc, height = curr_thresh))
    if (tolower(in_val) == "q") stop("Terminated by user.")

    new_t <- suppressWarnings(as.numeric(in_val))
    if (!is.na(new_t) && new_t > 0) {
      curr_thresh <- new_t
    } else {
      cat("  (unrecognised input - enter 'y', 'q', or a positive number)\n")
    }
  }
}


# =============================================================================
# SECTION 6: REFERENCE SIGNATURES
# =============================================================================
# WHY THE RAW PER-VARIETY q90 IS NOT USED AS A THRESHOLD
# ------------------------------------------------------
# A variety with n replicates has n(n-1)/2 within-pairs. With R's default
# quantile type the 0.9 quantile of 1 pair IS that pair, of 3 pairs is 80% of
# the way to the maximum, and of 6 pairs about 90% of the way. For the common
# 2-3 replicate case the "upper confidence limit" is therefore the WORST
# observed replicate pair, and its meaning changes with n - so limits are not
# comparable across varieties. Pairs are also non-independent (effective n is
# the number of samples, not pairs).
#
# Worse, an impure reference has large within-variety distances, hence a large
# limit, hence a permissive threshold - so the least trustworthy references
# would attract the most farmer samples. On the maize panel 10 of 62 varieties
# had a limit exceeding the distance to their own nearest neighbour.
#
# Three corrections, in order of importance:
#   1. NEIGHBOUR CAP.  threshold <= alpha * min distance to the nearest other
#      bin. A threshold must never reach more than partway into the neighbour's
#      territory. This makes the failure mode impossible by construction.
#   2. SHRINKAGE.  w = n / (n + k) toward a global value, so a 2-replicate
#      variety mostly borrows the global and a 20-replicate variety mostly uses
#      its own.
#   3. TWO-STAGE GLOBAL.  the global value is the median ACROSS varieties of
#      their per-variety statistic, not a quantile of pooled pairs. Pooling
#      pairs let a handful of high-replicate varieties dominate: on the maize
#      panel 6 varieties supplied 54% of the pooled distribution while the 7
#      varieties that actually needed the fallback supplied 0.08% of it.
#
# UCL_source records which rule bound each threshold, so a well-calibrated
# variety is distinguishable from a borrowed guess.
# =============================================================================

generate_reference_signatures <- function(matrices, curation, meta, config, out_dir) {

  cat("\n--- Step 5: Generating Reference Signatures ---\n")

  scfg      <- config$signature %||% list()
  q_level   <- scfg$ucl_quantile        %||% 0.9
  k_shrink  <- scfg$shrinkage_k         %||% 3
  alpha_cap <- scfg$neighbour_cap_alpha %||% 0.5
  min_reps  <- scfg$min_reps_for_own    %||% 3
  cls_good  <- scfg$resolvable_ratio    %||% 2.0
  cls_marg  <- scfg$marginal_ratio      %||% 1.2

  cluster_map           <- curation$cluster_map
  representative_labels <- curation$representative_labels
  final_lookup_table    <- curation$final_lookup_table

  all_signatures <- list()
  diagnostics    <- list()

  sample_counts <- cluster_map %>%
    group_by(reference_variety = reference) %>%
    summarise(N_Samples = n(), .groups = "drop")

  label_counts <- cluster_map %>%
    group_by(representative_label) %>%
    summarise(N_Reference_Samples_In_Label = n(), .groups = "drop")

  bin_sizes <- final_lookup_table %>%
    group_by(representative_label) %>%
    summarise(Consensus_Bin_Size = n(), .groups = "drop")

  clean_lookup <- cluster_map %>%
    select(short_name, reference, representative_label, cluster_id)

  for (p_name in names(matrices)) {

    dist_matrix <- matrices[[p_name]]
    if (is.null(dist_matrix)) next

    cat(paste0("  - ", p_name, "\n"))

    melted <- as.matrix(dist_matrix) %>%
      reshape2::melt(varnames = c("sample1", "sample2"), value.name = "distance") %>%
      mutate(sample1 = as.character(sample1), sample2 = as.character(sample2)) %>%
      filter(sample1 < sample2) %>%
      left_join(clean_lookup, by = c("sample1" = "short_name")) %>%
      rename(reference1 = reference, rep_label1 = representative_label, cluster_id1 = cluster_id) %>%
      left_join(clean_lookup, by = c("sample2" = "short_name")) %>%
      rename(reference2 = reference, rep_label2 = representative_label, cluster_id2 = cluster_id) %>%
      filter(!is.na(reference1), !is.na(reference2))

    # --- Within-VARIETY statistics ---------------------------------------
    within_variety <- melted %>%
      filter(reference1 == reference2) %>%
      group_by(reference_variety = reference1) %>%
      summarise(
        within_variety_median  = median(distance, na.rm = TRUE),
        within_variety_q90     = quantile(distance, q_level, na.rm = TRUE, names = FALSE),
        within_variety_n_pairs = n(),
        .groups = "drop"
      )

    # --- Within-LABEL statistics -----------------------------------------
    # Classification assigns a representative LABEL, so the spread that matters
    # for a threshold is the spread within the label (which legitimately
    # includes synonym-to-synonym distances), not within a single variety name.
    within_label <- melted %>%
      filter(rep_label1 == rep_label2) %>%
      group_by(representative_label = rep_label1) %>%
      summarise(
        within_label_median  = median(distance, na.rm = TRUE),
        within_label_q90     = quantile(distance, q_level, na.rm = TRUE, names = FALSE),
        within_label_n_pairs = n(),
        .groups = "drop"
      )

    # Two-stage global: one value per label first, then the median across
    # labels that have enough replicates to speak for themselves.
    eligible <- within_label %>%
      left_join(label_counts, by = "representative_label") %>%
      filter(!is.na(N_Reference_Samples_In_Label),
             N_Reference_Samples_In_Label >= min_reps)

    global_fallback <- if (nrow(eligible) > 0) {
      median(eligible$within_label_q90, na.rm = TRUE)
    } else {
      median(within_label$within_label_q90, na.rm = TRUE)
    }

    if (!is.finite(global_fallback)) global_fallback <- NA_real_

    cat(paste0("      global fallback (two-stage) = ",
               ifelse(is.na(global_fallback), "NA", round(global_fallback, 4)), "\n"))

    # --- Distance to the bin representative ------------------------------
    dist_to_rep <- melted %>%
      filter(cluster_id1 == cluster_id2) %>%
      filter(reference1 != reference2) %>%
      filter(reference1 == rep_label1 | reference2 == rep_label2) %>%
      # as.character() matters: when every proposed merge has been refused by the
      # breeder this frame is EMPTY, and ifelse() on zero-length input returns
      # logical(0). The join below would then fail on a character/logical type
      # mismatch rather than simply finding nothing to join.
      mutate(synonym_variety = as.character(
        ifelse(reference1 == rep_label1, reference2, reference1))) %>%
      group_by(reference_variety = synonym_variety) %>%
      summarise(
        mean_dist_to_representative   = mean(distance, na.rm = TRUE),
        median_dist_to_representative = median(distance, na.rm = TRUE),
        n_pairs_to_representative     = n(),
        .groups = "drop"
      )

    # --- Between-bin distances -------------------------------------------
    # The group-pair key is built symmetrically. Previously the pair (A,B) was
    # split across rows (A,B) and (B,A) depending on which SAMPLE NAME sorted
    # first, so each mean covered an arbitrary, naming-dependent subset of the
    # relevant pairs - and a bin could be missing from the result entirely.
    between_bins <- melted %>%
      filter(rep_label1 != rep_label2) %>%
      mutate(
        bin_a = pmin(rep_label1, rep_label2),
        bin_b = pmax(rep_label1, rep_label2)
      ) %>%
      group_by(bin_a, bin_b) %>%
      summarise(
        pair_min    = min(distance, na.rm = TRUE),
        pair_median = median(distance, na.rm = TRUE),
        pair_mean   = mean(distance, na.rm = TRUE),
        .groups = "drop"
      )

    # Expand to both directions so every bin appears as a focal bin.
    between_long <- bind_rows(
      between_bins %>% rename(focal = bin_a, other = bin_b),
      between_bins %>% rename(focal = bin_b, other = bin_a)
    )

    # A panel collapsed to a single bin leaves no between-bin pairs at all, so
    # every min() would be over an empty set. Inf is mapped back to NA, which the
    # threshold logic already treats as "no cap available".
    safe_min <- function(x) {
      x <- x[is.finite(x)]
      if (length(x) == 0) NA_real_ else min(x)
    }

    nearest_neighbours <- between_long %>%
      group_by(representative_label = focal) %>%
      summarise(
        # min drives the safety cap: confusion is created by the CLOSEST pair,
        # not by the average separation.
        min_dist_to_nearest_group    = safe_min(pair_min),
        median_dist_to_nearest_group = safe_min(pair_median),
        mean_score_to_nearest_neighbor_group = safe_min(pair_mean),
        nearest_group_label          = if (all(is.na(pair_mean))) NA_character_
                                       else other[which.min(pair_mean)],
        .groups = "drop"
      )

    # --- Assemble ---------------------------------------------------------
    sig <- final_lookup_table %>%
      left_join(sample_counts, by = "reference_variety") %>%
      left_join(label_counts,  by = "representative_label") %>%
      left_join(bin_sizes,     by = "representative_label") %>%
      left_join(within_variety, by = "reference_variety") %>%
      left_join(within_label,   by = "representative_label") %>%
      left_join(dist_to_rep,    by = "reference_variety") %>%
      left_join(nearest_neighbours, by = "representative_label") %>%
      mutate(
        # Retained under its original name so nothing downstream breaks; it is
        # the RAW within-variety q90 and is no longer used as a threshold.
        upper_confidence_limit = coalesce(within_variety_q90, global_fallback),

        mean_dist_to_representative = ifelse(
          reference_variety == representative_label, 0, mean_dist_to_representative
        ),
        median_dist_to_representative = ifelse(
          reference_variety == representative_label, 0, median_dist_to_representative
        ),

        N_Reps = coalesce(N_Reference_Samples_In_Label, N_Samples, 0L),

        # 1. base statistic, at LABEL level
        base_spread = coalesce(within_label_q90, global_fallback),

        # 2. shrink toward the global according to replicate support
        #
        # NOTE: a plain if/else, NOT ifelse(). global_fallback is a length-1
        # scalar, and ifelse() returns a result the length of its CONDITION - so
        # ifelse(is.na(global_fallback), ...) would silently collapse this whole
        # column to one recycled value, giving every bin an identical threshold.
        shrink_weight = N_Reps / (N_Reps + k_shrink),
        shrunk_spread = if (is.na(global_fallback)) {
          base_spread
        } else {
          shrink_weight * base_spread + (1 - shrink_weight) * global_fallback
        },

        # 3. never reach more than alpha of the way to the nearest other bin
        cap_value = alpha_cap * min_dist_to_nearest_group,
        threshold_variety = pmin(shrunk_spread, cap_value, na.rm = TRUE),

        UCL_source = case_when(
          !is.na(cap_value) & !is.na(shrunk_spread) &
            cap_value < shrunk_spread                         ~ "capped",
          is.na(within_label_q90)                             ~ "global",
          N_Reps < min_reps                                   ~ "shrunk",
          TRUE                                                ~ "own"
        ),

        Ref_Distinctiveness = min_dist_to_nearest_group / base_spread,

        Reference_Quality_Class = case_when(
          is.na(Ref_Distinctiveness)         ~ "Unknown",
          Ref_Distinctiveness >= cls_good    ~ "Resolvable",
          Ref_Distinctiveness >= cls_marg    ~ "Marginal",
          TRUE                               ~ "Unresolvable"
        ),

        Pipeline = p_name
      ) %>%
      select(-shrink_weight)

    all_signatures[[p_name]] <- sig
    diagnostics[[p_name]]    <- melted

    n_capped <- sum(sig$UCL_source == "capped", na.rm = TRUE)
    n_unres  <- sum(sig$Reference_Quality_Class == "Unresolvable", na.rm = TRUE)
    cat(paste0("      ", n_capped, " of ", nrow(sig),
               " thresholds bound by the neighbour cap; ",
               n_unres, " varieties classed Unresolvable.\n"))

    # --- Existing diagnostic distribution plot (styling unchanged) -------
    melted_diag <- melted %>%
      mutate(
        comparison_type = case_when(
          reference1 == reference2 ~ "1. Within-Variety",
          cluster_id1 != cluster_id2 ~ "2. Between-Group",
          TRUE ~ "3. Within-Group (Synonym)"
        )
      ) %>%
      filter(comparison_type != "3. Within-Group (Synonym)")

    p_dist <- ggplot(melted_diag, aes(x = comparison_type, y = distance, fill = comparison_type)) +
      geom_violin(trim = FALSE) +
      geom_boxplot(width = 0.1, fill = "white") +
      labs(title = paste("Distribution:", p_name),
           subtitle = paste("Global intravarietal fallback (two-stage):",
                            round(global_fallback, 4)),
           x = "Comparison", y = "Distance") +
      theme_bw() + theme(legend.position = "none")

    ggsave(file.path(out_dir, paste0("Diagnostic_Distribution_", p_name, ".pdf")), p_dist)
  }

  list(
    signatures  = bind_rows(all_signatures),
    diagnostics = diagnostics
  )
}


# =============================================================================
# SECTION 7: VISUALISATION
# =============================================================================

# --- Existing dendrogram (appearance deliberately unchanged) ---------------
create_final_visualizations <- function(hc, res, meta, thresh, out) {

  dend_all <- as.dendrogram(hc)

  sample_to_rep_label <- res$cluster_map %>%
    select(short_name, representative_label)

  unique_rep_labels <- sort(unique(sample_to_rep_label$representative_label))
  palette <- RColorBrewer::brewer.pal(min(max(length(unique_rep_labels), 3), 8), "Dark2")
  label_colors <- colorRampPalette(palette)(length(unique_rep_labels))
  names(label_colors) <- unique_rep_labels

  ordered_metadata <- meta[hc$order, ] %>% left_join(sample_to_rep_label, by = "short_name")

  dend_all <- dend_all %>%
    set("labels", ordered_metadata$reference) %>%
    set("labels_col", label_colors[ordered_metadata$representative_label]) %>%
    set("labels_cex", 0.7)

  pdf(file.path(out, "All_Reference_Dendrogram.pdf"), width = 20, height = max(15, nrow(meta) * 0.1))
  par(mar = c(5, 4, 4, 15))
  plot(dend_all, horiz = TRUE, main = "Strict Clustering of All References (Complete Linkage)")
  abline(v = thresh, col = "red", lty = 2, lwd = 1.5)
  dev.off()
}


# --- New panel-quality diagnostics ---------------------------------------
# With references like these, no single number survives contact with the panel.
# These plots are the mechanism by which an analyst decides which varieties the
# pipeline is allowed to be confident about.
create_panel_quality_plots <- function(signatures, diagnostics, out_dir) {

  cat("\n  - Reference panel quality plots...\n")

  quality_colours <- c(
    "Resolvable"   = "#009E73",
    "Marginal"     = "#E69F00",
    "Unresolvable" = "#D55E00",
    "Unknown"      = "grey60"
  )

  for (p_name in unique(signatures$Pipeline)) {

    sig <- signatures %>%
      filter(Pipeline == p_name) %>%
      distinct(representative_label, .keep_all = TRUE) %>%
      filter(!is.na(base_spread), !is.na(min_dist_to_nearest_group))

    if (nrow(sig) < 2) next

    # A. Which references can carry a confident call?
    lim <- max(c(sig$base_spread, sig$min_dist_to_nearest_group), na.rm = TRUE) * 1.05

    p_panel <- ggplot(sig, aes(x = base_spread, y = min_dist_to_nearest_group)) +
      geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed", linewidth = 1) +
      geom_abline(slope = 2, intercept = 0, colour = "grey50", linetype = "dotted") +
      geom_point(aes(colour = Reference_Quality_Class, size = N_Reps), alpha = 0.85) +
      scale_colour_manual(values = quality_colours, name = "Quality class") +
      scale_size_continuous(name = "Reference samples") +
      coord_cartesian(xlim = c(0, lim), ylim = c(0, lim)) +
      labs(
        title = paste("Reference panel quality:", p_name),
        subtitle = paste0("Below the red line the threshold would reach past the nearest other bin. ",
                          "Above the dotted line the neighbour is at least 2x the within-bin spread."),
        x = "Within-bin spread (q90)",
        y = "Distance to nearest other bin (min)"
      ) +
      theme_bw()

    ggsave(file.path(out_dir, paste0("Plot_Panel_Quality_", p_name, ".pdf")),
           p_panel, width = 9, height = 7)

    # B. Per-variety within spread, against the global fallback
    melted <- diagnostics[[p_name]]
    if (!is.null(melted)) {

      within_only <- melted %>% filter(reference1 == reference2)

      if (nrow(within_only) > 0) {
        ordering <- within_only %>%
          group_by(reference1) %>%
          summarise(m = median(distance, na.rm = TRUE), .groups = "drop") %>%
          arrange(m)

        within_only <- within_only %>%
          mutate(reference1 = factor(reference1, levels = ordering$reference1))

        fallback <- median(
          signatures$base_spread[signatures$Pipeline == p_name], na.rm = TRUE
        )

        p_spread <- ggplot(within_only, aes(x = reference1, y = distance)) +
          geom_boxplot(outlier.size = 0.5, fill = "#56B4E9", alpha = 0.7) +
          geom_hline(yintercept = fallback, colour = "red", linetype = "dashed") +
          coord_flip() +
          labs(
            title = paste("Within-variety spread by reference variety:", p_name),
            subtitle = "Red line: median of the per-bin q90 values (the two-stage global)",
            x = "", y = "Within-variety distance"
          ) +
          theme_bw() +
          theme(axis.text.y = element_text(size = 6))

        ggsave(file.path(out_dir, paste0("Plot_Within_Variety_Spread_", p_name, ".pdf")),
               p_spread, width = 9, height = max(7, nrow(ordering) * 0.16))
      }
    }
  }
}


# --- Separability heatmap over bins --------------------------------------
create_separability_heatmap <- function(label_matrices, signatures, out_dir) {

  for (p_name in names(label_matrices)) {

    lm <- label_matrices[[p_name]]
    if (is.null(lm) || nrow(lm) < 3) next

    within <- diag(lm)
    names(within) <- rownames(lm)

    long <- reshape2::melt(lm, varnames = c("bin_a", "bin_b"), value.name = "distance") %>%
      mutate(
        bin_a = as.character(bin_a),
        bin_b = as.character(bin_b),
        floor_val = pmax(within[bin_a], within[bin_b], na.rm = TRUE),
        ratio = distance / floor_val
      )

    p_heat <- ggplot(long, aes(x = bin_a, y = bin_b, fill = pmin(ratio, 4))) +
      geom_tile() +
      scale_fill_gradient2(
        low = "#D55E00", mid = "#F0E442", high = "#009E73",
        midpoint = 1.5, name = "Between /\nwithin"
      ) +
      labs(
        title = paste("Bin separability:", p_name),
        subtitle = "Values at or below 1 mean the two bins cannot be told apart",
        x = "", y = ""
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
        axis.text.y = element_text(size = 5)
      )

    ggsave(file.path(out_dir, paste0("Plot_Separability_Heatmap_", p_name, ".pdf")),
           p_heat, width = 11, height = 10)
  }
}


# =============================================================================
# SECTION 8: SAVING OUTPUTS
# =============================================================================

save_all_outputs <- function(qc_data, ref_mat, alt_mat, matrices, label_matrices,
                             cur, sigs, diversity_ref, out, run_af, config) {

  cat("\n--- Step 6: Saving Outputs ---\n")

  # Imputed matrix retained for convenience (PCA, external tooling). No distance
  # in this pipeline uses it any more.
  write.csv(qc_data$geno_obj$M.clean,
            file.path(out, "filtered_imputed_genotypes.csv"), row.names = TRUE)

  write.csv(qc_data$geno_uncalled,
            file.path(out, "filtered_genotypes_uncalled.csv"), row.names = TRUE)

  filtered_raw <- data.frame(MarkerName = rep(qc_data$filtered_snps, each = 2))
  tmp <- as.data.frame(matrix(nrow = 2 * length(qc_data$filtered_snps),
                              ncol = length(qc_data$filtered_samples)))

  tmp[seq(1, nrow(tmp), 2), ] <- ref_mat[qc_data$filtered_snps, qc_data$filtered_samples]
  tmp[seq(2, nrow(tmp), 2), ] <- alt_mat[qc_data$filtered_snps, qc_data$filtered_samples]
  colnames(tmp) <- qc_data$filtered_samples

  write.csv(cbind(filtered_raw, tmp), file.path(out, "filtered_raw_counts.csv"), row.names = FALSE)

  # Reference matrices for EVERY metric. Script 02 loads these instead of
  # recomputing (which guarantees identical scales) and script 04 needs the
  # label-level versions for the separation geometry.
  for (p_name in names(matrices)) {
    write.csv(as.matrix(matrices[[p_name]]),
              file.path(out, paste0("Reference_Matrix_", p_name, ".csv")))
  }
  for (p_name in names(label_matrices)) {
    if (is.null(label_matrices[[p_name]])) next
    write.csv(as.matrix(label_matrices[[p_name]]),
              file.path(out, paste0("Reference_Label_Matrix_", p_name, ".csv")))
  }

  # Kept at its historical filename for backwards compatibility.
  if (!is.null(matrices$Nei)) {
    write.csv(as.matrix(matrices$Nei),
              file.path(out, "Reference_Nei_Distance_Matrix.csv"))
  }

  write.csv(cur$final_lookup_table, file.path(out, "Reference_Set_Lookup_Table.csv"), row.names = FALSE)
  write.csv(sigs, file.path(out, "Reference_Signatures.csv"), row.names = FALSE)
  write.csv(diversity_ref, file.path(out, "Reference_Diversity_Summary.csv"), row.names = FALSE)

  saveRDS(
    list(
      run_af           = run_af,
      data_format      = config$data_format,
      pipeline_version = PIPELINE_VERSION,
      curation_height  = cur$final_threshold
    ),
    file.path(out, "pipeline_config.rds")
  )

  cat("Saved pipeline_config.rds for downstream scripts.\nAll files saved.\n")
}


# =============================================================================
# SECTION 9: MAIN EXECUTION WRAPPER
# =============================================================================

run_reference_characterization <- function(config) {

  cat("========================================================\n")
  cat("--- STEP 1: REFERENCE CHARACTERIZATION ---\n")
  cat("========================================================\n\n")

  output_dir <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  install_and_load_packages()

  ccfg <- config$curation %||% list()
  dcfg <- config$distance %||% list()

  # --- Load & QC ---------------------------------------------------------
  data_pkg <- load_and_prepare_data(
    config$metadata_file,
    config$input_file,
    config$data_format,
    config$ref_names_with_reps
  )

  qc_data <- run_global_qc(
    data_pkg$ref_counts,
    data_pkg$alt_counts,
    config$qc_call_rate,
    config$qc_sweep_sample,
    config$qc_maf,
    output_dir,
    config$data_format,
    geno_min_depth = dcfg$geno_min_depth %||% 0,
    qc_flag_cfg    = config$qc_flags %||% list()
  )

  meta_all <- data_pkg$metadata %>%
    filter(reference != "None", short_name %in% qc_data$filtered_samples) %>%
    mutate(short_name = as.character(short_name))

  if (!is.null(config$ref_names_with_reps) &&
      config$ref_names_with_reps %in% colnames(meta_all)) {
    cat(paste("\n  - Re-mapping 'reference' column to use grouping from:",
              config$ref_names_with_reps, "\n"))
    meta_all$reference <- meta_all[[config$ref_names_with_reps]]
  }

  ref_only_ref <- data_pkg$ref_counts[qc_data$filtered_snps, meta_all$short_name]
  ref_only_alt <- data_pkg$alt_counts[qc_data$filtered_snps, meta_all$short_name]

  # --- Distances ---------------------------------------------------------
  all_matrices <- build_reference_matrices(
    ref_only_ref, ref_only_alt,
    qc_data$geno_uncalled,
    meta_all$short_name,
    output_dir, config, data_pkg$run_af
  )

  nei_dist <- all_matrices$Nei

  # --- Evidence that does not depend on the cut height -------------------
  # Pairs blanked by the overlap floor are NA, which hclust() cannot accept.
  hc_full   <- hclust(as_hclust_safe_dist(nei_dist, "reference Nei matrix"),
                      method = "complete")
  node_tips <- build_node_tips(hc_full)

  tip_varieties <- meta_all$reference[hc_full$order]

  melted_within <- reshape2::melt(as.matrix(nei_dist),
                                  varnames = c("s1", "s2"), value.name = "distance") %>%
    mutate(s1 = as.character(s1), s2 = as.character(s2)) %>%
    filter(s1 < s2) %>%
    mutate(
      reference1 = meta_all$reference[match(s1, meta_all$short_name)],
      reference2 = meta_all$reference[match(s2, meta_all$short_name)]
    ) %>%
    filter(reference1 == reference2)

  purity <- score_variety_purity(melted_within, tip_varieties, ccfg)

  boot_support <- bootstrap_nearest_variety_support(
    ref_only_ref, ref_only_alt,
    sample_variety   = meta_all[, c("short_name", "reference")],
    n_boot           = ccfg$n_bootstrap %||% 50,
    min_overlap_frac = dcfg$min_pair_overlap %||% 0.3
  )

  # Closure so the interactive loop can re-score at any cut height.
  evidence_fn <- function(proposal, hc, height) {
    assign_verdicts(
      build_synonym_candidates(
        proposal, nei_dist, meta_all, hc, node_tips, tip_varieties,
        purity, boot_support, all_matrices, ccfg
      ),
      ccfg
    )
  }

  # --- Curation ----------------------------------------------------------
  decision_file <- ccfg$decision_file %||% file.path("data", "Synonym_Decisions.csv")
  use_interactive <- isTRUE(ccfg$interactive_curation) && interactive()

  if (use_interactive) {
    swept  <- find_synonyms_interactively(nei_dist, meta_all,
                                          config$initial_synonym_threshold, evidence_fn)
    height <- swept$height
    hc     <- swept$hc
  } else {
    height <- config$initial_synonym_threshold
    hc     <- hc_full
    cat("\n--- Step 4: Curation (non-interactive) ---\n")
    cat(paste0("  - Cut height from config: ", height, "\n"))
  }

  proposal   <- propose_bins_at_height(hc, meta_all, height)
  candidates <- evidence_fn(proposal, hc, height)

  if (!is.null(candidates) && nrow(candidates) > 0) {
    write.csv(candidates, file.path(output_dir, "Synonym_Candidates.csv"), row.names = FALSE)
    cat("\n  - Synonym_Candidates.csv written. Verdict summary:\n")
    print(table(candidates$Verdict))
    cat(paste0("\n  - To override these proposals, copy that file to '", decision_file,
               "',\n    fill in Breeder_Decision (MERGE / KEEP) and re-run step 1.\n"))
  } else {
    cat("\n  - No synonym candidates at this cut height.\n")
  }

  applied <- apply_synonym_decisions(proposal, decision_file)
  if (applied$applied > 0) {
    cat(paste0("  - Applied ", applied$applied,
               " breeder decisions from ", decision_file, "\n"))
  }

  cur_res <- finalise_curation(proposal, applied$lookup, hc, height)

  # --- Label-level reference matrices (needed by script 04) -------------
  label_map <- cur_res$cluster_map %>% select(short_name, representative_label)

  label_matrices <- lapply(all_matrices, function(m) {
    collapse_reference_matrix_to_labels(m, label_map)
  })
  names(label_matrices) <- names(all_matrices)

  # --- Signatures -------------------------------------------------------
  sig_out <- generate_reference_signatures(
    all_matrices, cur_res, meta_all, config, output_dir
  )

  # --- Reference diversity, the yardstick for farmer diversity ----------
  # Absolute diversity is close to uninterpretable across maize material types
  # (inbred ~ 0, F1 moderate and concentrated, OPV high and diffuse). What is
  # interpretable is a farmer sample's EXCESS over the variety it was assigned
  # to, which needs this table.
  div_min_depth <- (config$diversity %||% list())$min_depth %||% 2

  diversity_all <- calc_within_sample_diversity(
    ref_only_ref, ref_only_alt,
    min_depth      = div_min_depth,
    exact_genotype = !is_count_data(config$data_format)
  )

  diversity_ref <- diversity_all %>%
    left_join(label_map, by = c("Sample_ID" = "short_name")) %>%
    filter(!is.na(representative_label)) %>%
    group_by(representative_label) %>%
    summarise(
      Expected_Diversity_Ref  = median(Adjusted_Ho, na.rm = TRUE),
      Diversity_IQR_Ref       = IQR(Adjusted_Ho, na.rm = TRUE),
      Diversity_Min_Ref       = min(Adjusted_Ho, na.rm = TRUE),
      Diversity_Max_Ref       = max(Adjusted_Ho, na.rm = TRUE),
      N_Reference_Samples     = n(),
      .groups = "drop"
    )

  write.csv(diversity_all,
            file.path(output_dir, "Reference_Sample_Diversity.csv"), row.names = FALSE)

  # --- Visualisation ----------------------------------------------------
  create_final_visualizations(
    cur_res$hclust_object, cur_res, meta_all, cur_res$final_threshold, output_dir
  )
  create_panel_quality_plots(sig_out$signatures, sig_out$diagnostics, output_dir)
  create_separability_heatmap(label_matrices, sig_out$signatures, output_dir)

  # --- Save -------------------------------------------------------------
  save_all_outputs(
    qc_data, data_pkg$ref_counts, data_pkg$alt_counts,
    all_matrices, label_matrices,
    cur_res, sig_out$signatures, diversity_ref,
    output_dir, data_pkg$run_af, config
  )

  cat("\n--- STEP 1 COMPLETE ---\n")
}


# =============================================================================
# INTERACTIVE TESTING / DEBUGGING
# =============================================================================
if (FALSE) {
  if (!require("yaml")) install.packages("yaml")
  config <- yaml::read_yaml("config.yml")
  source("R/00_distance_functions.R")
  run_reference_characterization(config)
}
