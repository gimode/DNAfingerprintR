# ==============================================================================
# Title:       Distance functions
# Author:      Davis Gimode
# Description: This script holds the distance metrics and sample statistics
#              shared by every step of the pipeline.
#
# Workflow:
#   1. Constants and file reading
#   2. Small shared helpers
#   3. Nei's distance
#   4. Identity by state (IBS)
#   5. Allele fraction distance
#   6. Within-sample diversity
#   7. Per-sample QC
#   8. Variety-level aggregation
#   9. Two-component mixture geometry
#   10. Two-component unmixing (count data)
#   11. Match quality scale
#   12. External reference-by-reference distances
#   13. Label-level reference matrices
#
# All distances are computed on loci called in both samples of a pair, without
# imputation. Numeric 0/1/2 input is turned into counts with a depth of 2 per
# locus before it reaches these functions.
# ==============================================================================


# 1. Constants and file reading ------------------------------------------------

# Version stamp. Run_pipeline.R recomputes everything when cached outputs carry
# a different version, so it should be raised whenever results change.
PIPELINE_VERSION <- "2.1.0"


# Return b when a is NULL (used for config defaults)
`%||%` <- function(a, b) if (is.null(a)) b else a


# Short pipeline name for plot labels: Allele_Fraction becomes AF, and any
# name can be shortened through 'pipeline_labels' in config.yml
pipeline_display_name <- function(p, config = NULL) {
  labels <- c(unlist(config$pipeline_labels), Allele_Fraction = "AF")
  if (p %in% names(labels)) labels[[p]] else p
}


# Attach packages, stopping with one clear message if any are missing
load_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing packages: ", paste(missing, collapse = ", "),
         ". Run source(\"tools/install_packages.R\") first.", call. = FALSE)
  }
  for (pkg in pkgs) library(pkg, character.only = TRUE)
}


# Columns that hold sample, marker or variety names. These are always read as
# text, which is necessary to keep leading zeros and to make IDs from
# different files match.
PIPELINE_ID_COLUMNS <- c(
  "Sample_ID", "short_name", "MarkerName",
  "Farmer_Sample_ID", "Reference_Sample_ID",
  "short_name_sample", "short_name_reference",
  "reference", "reference_variety", "representative_label",
  "Representative_Label", "Consensus_Label",
  "Assigned_Representative_Label", "Best_Match_Variety",
  "True_Variety", "True_Label", "Label_Best", "Label_Second",
  "Bin_Best", "Bin_Second", "nearest_group_label",
  "candidate_synonym", "proposed_representative", "variety", "material_class"
)

# Read a CSV, keeping the ID columns as text
read_csv_ids_as_character <- function(path, ...) {

  header <- names(utils::read.csv(path, nrows = 0, ...))
  id_cols <- intersect(header, PIPELINE_ID_COLUMNS)

  col_classes <- if (length(id_cols) > 0) {
    setNames(rep("character", length(id_cols)), id_cols)
  } else {
    NA
  }

  utils::read.csv(path, colClasses = col_classes, stringsAsFactors = FALSE, ...)
}


# Standard metadata column names. Each one can be pointed at a differently
# named column through metadata_columns in config.yml.
#   sample_id          sample ID, matching the genotype file
#   reference          variety name for reference samples, "None" or blank
#                      for farmer samples
#   material_class     material type (e.g. inbred, hybrid, OPV); optional
#   source             where the sample came from; optional
#   purported_variety  variety the sample was sold or reported as; optional
METADATA_COLUMNS <- c(
  sample_id         = "short_name",
  reference         = "reference",
  material_class    = "material_class",
  source            = "source",
  purported_variety = "purported_variety"
)

# Read the metadata file and rename mapped columns to the standard names
read_metadata <- function(path, columns = NULL) {

  mapping <- METADATA_COLUMNS
  for (role in intersect(names(columns), names(mapping))) {
    mapping[[role]] <- columns[[role]]
  }

  # read.csv() makes column names syntactic, so the mapping is too
  mapping <- setNames(make.names(mapping), names(mapping))

  header  <- names(utils::read.csv(path, nrows = 0))
  as_text <- intersect(header, c(PIPELINE_ID_COLUMNS, mapping[["sample_id"]], mapping[["reference"]]))
  col_classes <- if (length(as_text) > 0) setNames(rep("character", length(as_text)), as_text) else NA

  meta <- utils::read.csv(path, colClasses = col_classes, stringsAsFactors = FALSE)

  for (role in names(mapping)) {
    from <- mapping[[role]]
    to   <- METADATA_COLUMNS[[role]]
    if (from == to || !(from %in% names(meta))) next
    # A column already using the standard name gives way to the mapped one
    if (to %in% names(meta)) names(meta)[names(meta) == to] <- paste0(to, "_unmapped")
    names(meta)[names(meta) == from] <- to
  }

  meta
}


# Read a matrix whose row names are sample IDs, keeping the IDs as text
read_matrix_ids_as_character <- function(path, ...) {

  header_line <- readLines(path, n = 1, warn = FALSE)
  n_fields <- length(scan(text = header_line, what = "", sep = ",",
                          quiet = TRUE, quote = "\""))

  col_classes <- c("character", rep(NA, max(n_fields - 1, 0)))

  utils::read.csv(path, row.names = 1, check.names = FALSE,
                  colClasses = col_classes, ...)
}


# Read a square distance matrix, keeping the IDs as text
read_square_matrix <- function(path, ...) {
  m <- as.matrix(read_matrix_ids_as_character(path, ...))
  colnames(m) <- rownames(m)
  m
}


# 2. Small shared helpers ------------------------------------------------------

# TRUE for real read counts, FALSE for numeric input converted to counts
is_count_data <- function(data_format) {
  identical(data_format, "counts")
}


# Total depth per locus per sample, with zero depth stored as NA
locus_depth <- function(ref_counts, alt_counts) {
  depth <- as.matrix(ref_counts) + as.matrix(alt_counts)
  depth[depth == 0] <- NA
  depth
}


# Alternate allele fraction (loci x samples)
#   min_depth: loci below this depth are set to NA
#   shrink:    use (alt + 0.5) / (depth + 1), which pulls low-depth loci slightly
#              toward 0.5 so a single read cannot set a fraction of 0 or 1
allele_fraction_matrix <- function(ref_counts,
                                   alt_counts,
                                   min_depth = 1,
                                   shrink    = FALSE) {

  ref_counts <- as.matrix(ref_counts)
  alt_counts <- as.matrix(alt_counts)
  depth      <- locus_depth(ref_counts, alt_counts)

  p_alt <- if (shrink) {
    (alt_counts + 0.5) / (depth + 1)
  } else {
    alt_counts / depth
  }

  # The depth filter is applied after shrinkage so it is not undone
  p_alt[is.na(depth) | depth < min_depth] <- NA

  p_alt
}


# Number of loci shared by each pair of samples (samples x samples).
# mask_loci_by_sample is a logical loci x samples matrix, TRUE where called.
pairwise_overlap <- function(mask_loci_by_sample) {
  crossprod(mask_loci_by_sample * 1)
}


# Set distances to NA for pairs that share too few loci
apply_overlap_floor <- function(dist_matrix,
                                overlap_counts,
                                n_loci_total,
                                min_overlap_frac) {

  if (is.null(min_overlap_frac) || min_overlap_frac <= 0) return(dist_matrix)

  floor_n  <- min_overlap_frac * n_loci_total
  too_thin <- overlap_counts < floor_n

  if (any(too_thin, na.rm = TRUE)) {
    n_bad <- (sum(too_thin, na.rm = TRUE) - sum(diag(too_thin), na.rm = TRUE)) / 2
    if (n_bad > 0) {
      cat(paste0("      - ", round(n_bad),
                 " sample pairs dropped to NA (fewer than ",
                 round(floor_n), " shared loci).\n"))
    }
  }

  dist_matrix[too_thin] <- NA
  diag(dist_matrix)     <- 0
  dist_matrix
}


# Prepare a distance matrix for hclust(), which cannot handle NA. Pairs with
# too little shared data get the largest observed distance, so they join the
# tree near the root and are never proposed as synonyms. Only clustering and
# plots use this; the scores keep their NAs.
as_hclust_safe_dist <- function(dist_matrix, label = "distance matrix") {

  D <- as.matrix(dist_matrix)

  if (all(is.na(D))) {
    stop(paste0("Every distance in the ", label, " is NA. Lower ",
                "distance$min_pair_overlap or raise the marker call-rate filter."))
  }

  n_na <- sum(is.na(D))

  if (n_na > 0) {
    worst <- max(D, na.rm = TRUE)

    affected <- rownames(D)[apply(D, 1, function(x) any(is.na(x)))]

    cat(paste0("    - ", label, ": ", n_na / 2,
               " pair(s) had no usable distance and were set to the maximum ",
               "observed (", round(worst, 4), ") so the tree can be built.\n"))
    cat(paste0("      ", length(affected),
               " sample(s) involved; they will attach near the root: ",
               paste(utils::head(affected, 6), collapse = ", "),
               ifelse(length(affected) > 6, ", ...", ""), "\n"))

    D[is.na(D)] <- worst
  }

  diag(D) <- 0
  as.dist(D)
}


# 3. Nei's distance ------------------------------------------------------------
# D = -ln(I), with I = J_xy / sqrt(J_x * J_y), where J_x and J_y are summed over
# the loci shared with the partner sample, as J_xy is.

calc_nei_distance <- function(ref_counts,
                              alt_counts,
                              min_overlap_frac = 0.3,
                              eps              = 1e-12,
                              verbose          = TRUE) {

  if (verbose) cat("    - Nei's distance (pairwise-complete)...\n")

  ref_counts <- as.matrix(ref_counts)
  alt_counts <- as.matrix(alt_counts)

  depth <- locus_depth(ref_counts, alt_counts)
  p_alt <- alt_counts / depth
  p_ref <- 1 - p_alt

  called <- !is.na(p_alt)

  # Setting uncalled loci to zero keeps them out of all three sums, so each
  # pair is compared only on loci called in both samples
  A <- p_alt; A[!called] <- 0
  B <- p_ref; B[!called] <- 0
  M <- called * 1

  J_xy <- crossprod(A) + crossprod(B)
  S    <- crossprod(A^2 + B^2, M)

  denom <- sqrt(S * t(S))

  I <- J_xy / denom
  I[!is.finite(I)] <- NA

  # Avoids Inf for pairs that share no alleles
  D <- -log(pmax(I, eps))

  # Small negatives are rounding error between identical samples
  D[!is.na(D) & D < 0] <- 0
  diag(D) <- 0

  dimnames(D) <- list(colnames(ref_counts), colnames(ref_counts))

  D <- apply_overlap_floor(
    dist_matrix      = D,
    overlap_counts   = crossprod(M),
    n_loci_total     = nrow(ref_counts),
    min_overlap_frac = min_overlap_frac
  )

  D
}


# 4. Identity by state (IBS) ---------------------------------------------------
# geno: samples x markers, coded 0/1/2 with NA for uncalled loci. The matrix is
# not imputed, since imputation pulls every sample toward the panel mean.

calc_ibs_distance <- function(geno,
                              work_dir,
                              min_overlap_frac = 0.3,
                              sample_ids       = NULL,
                              verbose          = TRUE) {

  if (verbose) cat("    - IBS distance (un-imputed genotypes)...\n")

  geno <- as.matrix(geno)
  if (is.null(sample_ids)) sample_ids <- rownames(geno)

  geno <- geno[sample_ids, , drop = FALSE]

  # SNPRelate is attached by the step scripts before this runs
  if (!exists("snpgdsCreateGeno")) {
    stop("SNPRelate is not attached. Call the script's install_and_load_* helper first.")
  }

  gds_file <- file.path(work_dir, paste0("temp_ibs_", basename(tempfile("")), ".gds"))

  snpgdsCreateGeno(
    gds_file,
    genmat      = t(geno),
    sample.id   = rownames(geno),
    snp.id      = colnames(geno),
    snpfirstdim = TRUE
  )

  gds <- snpgdsOpen(gds_file)
  on.exit({
    snpgdsClose(gds)
    unlink(gds_file)
  }, add = TRUE)

  # Keep loci that are monomorphic among these samples, so the locus set does
  # not depend on which samples are in the call (references only in step 1,
  # all samples in step 3)
  ibs_res <- snpgdsIBS(gds, autosome.only = FALSE, remove.monosnp = FALSE,
                       verbose = FALSE)

  # snpgdsIBS() returns samples in its own order, so labels must come from the
  # returned object
  D <- 1 - ibs_res$ibs
  dimnames(D) <- list(ibs_res$sample.id, ibs_res$sample.id)

  D[!is.na(D) & D < 0] <- 0
  diag(D) <- 0

  # Back to the input order, to match the other metrics
  D <- D[rownames(geno), rownames(geno), drop = FALSE]

  mask <- t(!is.na(geno))   # loci x samples, to match pairwise_overlap()

  apply_overlap_floor(
    dist_matrix      = D,
    overlap_counts   = pairwise_overlap(mask),
    n_loci_total     = ncol(geno),
    min_overlap_frac = min_overlap_frac
  )
}


# 5. Allele fraction distance --------------------------------------------------
# d(i, j) = mean over shared loci of |p_alt_i - p_alt_j|, bounded between 0
# and 1. Working on fractions rather than raw counts keeps the distance
# independent of read depth.

calc_af_distance <- function(p_mat,
                             cols_a           = NULL,
                             cols_b           = NULL,
                             min_overlap_frac = 0.3,
                             verbose          = TRUE) {

  if (verbose) cat("    - Allele-Fraction distance (depth-invariant)...\n")

  p_mat <- as.matrix(p_mat)
  if (is.null(cols_a)) cols_a <- colnames(p_mat)
  if (is.null(cols_b)) cols_b <- colnames(p_mat)

  P_a <- p_mat[, cols_a, drop = FALSE]
  P_b <- p_mat[, cols_b, drop = FALSE]

  n_loci  <- nrow(p_mat)
  floor_n <- if (is.null(min_overlap_frac)) 0 else min_overlap_frac * n_loci

  D <- matrix(NA_real_, nrow = length(cols_a), ncol = length(cols_b),
              dimnames = list(cols_a, cols_b))

  # One pass per reference column, vectorised across the other samples
  for (j in seq_along(cols_b)) {

    diff_mat <- abs(P_a - P_b[, j])
    shared   <- !is.na(diff_mat)
    n_shared <- colSums(shared)

    vals <- colSums(diff_mat, na.rm = TRUE) / n_shared
    vals[n_shared < floor_n] <- NA

    D[, j] <- vals
  }

  # A sample compared with itself is exactly zero
  same <- intersect(cols_a, cols_b)
  if (length(same) > 0) D[cbind(same, same)] <- 0

  D
}


# 6. Within-sample diversity ---------------------------------------------------
# For a locus with depth d and k alternate reads:
#   h = 2k(d - k) / (d(d - 1)),  d >= 2
# This is an unbiased estimate of 2p(1 - p) at any depth, so low-coverage
# samples are not pushed toward homozygosity. The sample value is the mean over
# loci and ranges from 0 to 0.5. It is reported as Adjusted_Ho.
#
# For numeric input the allele fraction is known exactly (0, 0.5 or 1), so
# 2p(1 - p) is used directly. This keeps both formats on the same 0-0.5 scale.

calc_within_sample_diversity <- function(ref_counts,
                                         alt_counts,
                                         min_depth      = 2,
                                         exact_genotype = FALSE,
                                         verbose        = TRUE) {

  ref_counts <- as.matrix(ref_counts)
  alt_counts <- as.matrix(alt_counts)

  depth <- locus_depth(ref_counts, alt_counts)
  k     <- alt_counts

  h <- matrix(NA_real_, nrow = nrow(depth), ncol = ncol(depth))

  if (exact_genotype) {

    if (verbose) cat("    - Within-sample diversity (exact genotypes, plug-in 2p(1-p))...\n")

    usable <- !is.na(depth) & depth > 0
    p <- k[usable] / depth[usable]
    h[usable] <- 2 * p * (1 - p)

  } else {

    # (d - 1) in the denominator makes depth 2 the minimum
    min_depth <- max(2, min_depth)
    if (verbose) cat(paste0("    - Within-sample diversity (two-read estimator, min depth ",
                            min_depth, ")...\n"))

    usable <- !is.na(depth) & depth >= min_depth
    h[usable] <- 2 * k[usable] * (depth[usable] - k[usable]) /
                 (depth[usable] * (depth[usable] - 1))
  }

  n_loci <- colSums(usable)
  total  <- colSums(h, na.rm = TRUE)

  data.frame(
    Sample_ID               = colnames(ref_counts),
    Adjusted_Ho = ifelse(n_loci > 0, total / n_loci, NA_real_),
    N_Diversity_Loci        = n_loci,
    stringsAsFactors        = FALSE
  )
}


# 7. Per-sample QC -------------------------------------------------------------
# Low call rate and low depth can look like a mixture or a novel variety, so
# these columns separate technical failures from real results.

calc_sample_qc <- function(ref_counts,
                           alt_counts,
                           data_format) {

  ref_counts <- as.matrix(ref_counts)
  alt_counts <- as.matrix(alt_counts)

  depth <- ref_counts + alt_counts

  # Missing numeric genotypes become NA counts rather than 0/0, so the NA check
  # is needed for call rates to be counted correctly
  called <- !is.na(depth) & depth > 0

  n_loci    <- colSums(called)
  call_rate <- n_loci / nrow(ref_counts)

  # Depth means nothing for numeric input (always 2), so it is reported as NA
  mean_depth <- if (is_count_data(data_format)) {
    depth[!called] <- NA
    colMeans(depth, na.rm = TRUE)
  } else {
    rep(NA_real_, ncol(ref_counts))
  }

  data.frame(
    Sample_ID    = colnames(ref_counts),
    Call_Rate    = round(call_rate, 4),
    Mean_Depth   = round(mean_depth, 2),
    N_Loci_Used  = n_loci,
    stringsAsFactors = FALSE
  )
}


# Turn the QC numbers into a single flag. Cut-offs are fractions of the panel
# median, so the same settings work across crops and platforms.
assign_qc_flags <- function(qc_df,
                            min_call_rate_frac_of_median = 0.75,
                            min_depth_frac_of_median     = 0.40,
                            min_loci_frac_of_median      = 0.60) {

  med_call  <- stats::median(qc_df$Call_Rate,   na.rm = TRUE)
  med_depth <- stats::median(qc_df$Mean_Depth,  na.rm = TRUE)
  med_loci  <- stats::median(qc_df$N_Loci_Used, na.rm = TRUE)

  flag <- rep("OK", nrow(qc_df))

  low_loci <- !is.na(qc_df$N_Loci_Used) &
              qc_df$N_Loci_Used < min_loci_frac_of_median * med_loci
  flag[low_loci] <- "TOO_FEW_LOCI"

  if (!is.na(med_depth)) {
    low_depth <- !is.na(qc_df$Mean_Depth) &
                 qc_df$Mean_Depth < min_depth_frac_of_median * med_depth
    flag[low_depth & flag == "OK"] <- "LOW_DEPTH"
  }

  low_call <- !is.na(qc_df$Call_Rate) &
              qc_df$Call_Rate < min_call_rate_frac_of_median * med_call
  flag[low_call] <- "LOW_CALL_RATE"   # takes precedence, since it is usually the cause

  qc_df$QC_Flag <- flag
  qc_df
}


# 8. Variety-level aggregation -------------------------------------------------
# Collapse farmer-by-reference-sample distances to one distance per variety.
# The median is the default, to prevent a single poor replicate from drawing in
# farmer samples.

aggregate_to_variety <- function(dist_matrix,
                                 label_map,
                                 fun = c("median", "mean", "min")) {

  fun <- match.arg(fun)
  agg <- switch(fun,
    median = function(x) stats::median(x, na.rm = TRUE),
    mean   = function(x) mean(x, na.rm = TRUE),
    min    = function(x) suppressWarnings(min(x, na.rm = TRUE))
  )

  # label_map: data.frame(short_name, representative_label)
  keep <- intersect(colnames(dist_matrix), as.character(label_map$short_name))
  if (length(keep) == 0) stop("aggregate_to_variety(): no reference columns matched the label map.")

  dist_matrix <- dist_matrix[, keep, drop = FALSE]
  labels      <- label_map$representative_label[match(keep, as.character(label_map$short_name))]

  groups <- split(seq_along(keep), labels)

  out <- vapply(
    groups,
    function(idx) apply(dist_matrix[, idx, drop = FALSE], 1, agg),
    FUN.VALUE = numeric(nrow(dist_matrix))
  )

  # vapply returns a vector when there is only one row
  if (!is.matrix(out)) {
    out <- matrix(out, nrow = nrow(dist_matrix),
                  dimnames = list(rownames(dist_matrix), names(groups)))
  }

  out[!is.finite(out)] <- NA
  out
}


# Number of reference samples behind each label
label_replicate_counts <- function(label_map) {
  tab <- table(label_map$representative_label)
  data.frame(
    representative_label = names(tab),
    N_Reference_Samples  = as.integer(tab),
    stringsAsFactors     = FALSE
  )
}


# 9. Two-component mixture geometry --------------------------------------------
# From three distances (sample to best, d1; sample to second, d2; best to
# second, D), the sample's position along the line joining the two references:
#   x     = (d1^2 - d2^2 + D^2) / (2D)
#   share = x / D                 share attributable to the second variety
#   h     = sqrt(d1^2 - x^2)      distance off the line
# A large h means the sample is not a mix of these two references. The share
# is approximate, since Nei's distance is not Euclidean.

mixture_geometry <- function(d1, d2, D) {

  n   <- length(d1)
  out <- list(share = rep(NA_real_, n), offaxis = rep(NA_real_, n))

  ok <- !is.na(d1) & !is.na(d2) & !is.na(D) & D > 0
  if (!any(ok)) return(out)

  x <- (d1[ok]^2 - d2[ok]^2 + D[ok]^2) / (2 * D[ok])

  out$share[ok]   <- pmin(pmax(x / D[ok], 0), 1)
  out$offaxis[ok] <- sqrt(pmax(0, d1[ok]^2 - x^2)) / D[ok]

  out
}


# 10. Two-component unmixing (count data) --------------------------------------
# Fits p_sample = pi * p_R1 + (1 - pi) * p_R2 by least squares over loci where
# the two references differ:
#   pi_hat = sum((p_s - p_R2)(p_R1 - p_R2)) / sum((p_R1 - p_R2)^2)
# Returns the share of the second component, the RMSE and the dispersion around
# the fit. An F1 hybrid sits tightly on the fit, while a physical mixture is
# overdispersed, so dispersion helps tell the two apart. NA for numeric input.

fit_two_component_mixture <- function(p_sample,
                                      p_ref1,
                                      p_ref2,
                                      min_diff  = 0.5,
                                      min_loci  = 30) {

  blank <- list(share = NA_real_, rmse = NA_real_, dispersion = NA_real_, n_loci = 0L)

  informative <- !is.na(p_ref1) & !is.na(p_ref2) &
                 abs(p_ref1 - p_ref2) >= min_diff &
                 !is.na(p_sample)

  n_use <- sum(informative)
  if (n_use < min_loci) return(blank)

  ps <- p_sample[informative]
  r1 <- p_ref1[informative]
  r2 <- p_ref2[informative]

  denom <- sum((r1 - r2)^2)
  if (!is.finite(denom) || denom <= 0) return(blank)

  pi_hat <- sum((ps - r2) * (r1 - r2)) / denom
  pi_hat <- min(max(pi_hat, 0), 1)

  fitted <- pi_hat * r1 + (1 - pi_hat) * r2
  resid  <- ps - fitted

  list(
    share      = 1 - pi_hat,                       # share of the second component
    rmse       = sqrt(mean(resid^2)),
    dispersion = stats::sd(resid),
    n_loci     = as.integer(n_use)
  )
}


# 11. Match quality scale ------------------------------------------------------
# Puts a distance from any metric on a common 0-1 scale:
#   1 = as close as a replicate of the same variety (d0)
#   0 = as far as a typical unrelated variety (d_between)

standardise_match_quality <- function(distance, d0, d_between) {

  if (is.na(d0) || is.na(d_between) || d_between <= d0) {
    return(rep(NA_real_, length(distance)))
  }

  q <- (d_between - distance) / (d_between - d0)
  pmin(pmax(q, 0), 1)
}


# 12. External reference-by-reference distances --------------------------------
# Reads reference-vs-reference pairs from an external distance file, if it has
# them. These are needed for the separation and mixture columns of external
# pipelines. Without them those columns are NA and everything else works.

harvest_external_reference_matrix <- function(file_path,
                                             ref_sample_names) {

  ext <- try(utils::read.csv(file_path, stringsAsFactors = FALSE), silent = TRUE)
  if (inherits(ext, "try-error")) return(NULL)

  needed <- c("short_name_sample", "short_name_reference")
  if (!all(needed %in% colnames(ext))) return(NULL)

  score_col <- grep("(_score$)|(^distance$)", colnames(ext), value = TRUE)
  if (length(score_col) != 1) return(NULL)

  ref_pairs <- ext[ext$short_name_sample    %in% ref_sample_names &
                   ext$short_name_reference %in% ref_sample_names, , drop = FALSE]

  # A few stray self-pairs are not a reference block
  if (nrow(ref_pairs) < 3) return(NULL)

  present <- union(ref_pairs$short_name_sample, ref_pairs$short_name_reference)
  present <- intersect(ref_sample_names, present)
  if (length(present) < 3) return(NULL)

  D <- matrix(NA_real_, nrow = length(present), ncol = length(present),
              dimnames = list(present, present))

  i <- match(ref_pairs$short_name_sample,    present)
  j <- match(ref_pairs$short_name_reference, present)
  v <- as.numeric(ref_pairs[[score_col]])

  D[cbind(i, j)] <- v

  # Fill the other half where only one direction was given
  lower_missing <- is.na(D) & !is.na(t(D))
  D[lower_missing] <- t(D)[lower_missing]
  diag(D) <- 0

  D
}


# 13. Label-level reference matrices -------------------------------------------
# Label x label distance matrix, using the median over sample pairs to match
# the aggregation of farmer scores

collapse_reference_matrix_to_labels <- function(ref_matrix, label_map) {

  keep   <- intersect(rownames(ref_matrix), as.character(label_map$short_name))
  if (length(keep) < 2) return(NULL)

  ref_matrix <- ref_matrix[keep, keep, drop = FALSE]
  labels     <- label_map$representative_label[match(keep, as.character(label_map$short_name))]

  groups <- split(seq_along(keep), labels)
  nms    <- names(groups)

  out <- matrix(NA_real_, nrow = length(nms), ncol = length(nms),
                dimnames = list(nms, nms))

  for (a in seq_along(nms)) {
    for (b in a:length(nms)) {

      block <- ref_matrix[groups[[a]], groups[[b]], drop = FALSE]

      vals <- if (a == b) {
        # Within a label, use only replicate pairs (off-diagonal)
        if (length(groups[[a]]) < 2) NA_real_ else block[lower.tri(block)]
      } else {
        as.numeric(block)
      }

      m <- if (all(is.na(vals))) NA_real_ else stats::median(vals, na.rm = TRUE)
      out[a, b] <- m
      out[b, a] <- m
    }
  }

  out
}
