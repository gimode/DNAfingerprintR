# =============================================================================
# SCRIPT: 00_distance_functions.R
# =============================================================================
# Author: Bioinformatics Analyst
#
# PURPOSE
# -------
# Single, authoritative definition of every genetic distance and every
# sample-level statistic used anywhere in the pipeline.
#
# WHY THIS FILE EXISTS
# --------------------
# Scripts 01, 02, 03 and 04 previously each carried their own inline copy of the
# Nei and Allele-Fraction formulae. Those copies drifted apart, which meant
# farmer scores were not always on the same scale as the reference-derived
# thresholds they were compared against. Every metric now lives here exactly
# once, so a change is by construction applied everywhere.
#
# THE MISSINGNESS RULE (applies to all three metrics)
# ---------------------------------------------------
# Every distance is computed PAIRWISE-COMPLETE on UN-IMPUTED data: for a pair of
# samples, only loci called in BOTH samples contribute, and the normalising
# terms are restricted to that same locus set.
#
# This matters because the three metrics used to disagree for purely technical
# reasons:
#   - Nei   inflated distances with missingness (J_xy was pairwise-complete but
#           j_diag was not, so the denominator was too large)
#   - IBS   shrank distances (it ran on snpReady mean-imputed genotypes, which
#           pull every sample toward the panel mean)
#   - AF    inflated distances (a locus missing in one sample scored the maximum
#           dissimilarity of 1.0)
# Since call rate correlates with sample quality, those biases were systematic,
# not random - and cross-pipeline disagreement is interpreted as biology by the
# consensus logic in script 04.
#
# DATA-FORMAT COMPATIBILITY
# -------------------------
# The pipeline accepts true DArT counts ("counts") or numeric 0/1/2 genotypes
# ("numeric_standard" / "numeric_dart"). Numeric input is converted upstream to
# SYNTHETIC counts in which a locus carries a total depth of exactly 2.
# Consequences, handled explicitly below:
#   - Nei and IBS are unaffected (they use allele fractions / called genotypes).
#   - The Allele-Fraction pipeline is skipped for numeric input (run_af = FALSE),
#     because synthetic counts carry no real dosage information.
#   - Within-sample diversity uses an estimator that requires depth >= 2 and
#     degrades ANALYTICALLY to classical observed heterozygosity when depth is
#     exactly 2. One formula therefore serves both input formats.
#   - Mean read depth is reported as NA for numeric input; call rate stays valid.
# =============================================================================


# =============================================================================
# SECTION 0: PIPELINE CONSTANTS
# =============================================================================

# Bumped whenever a change alters numeric output. Run_pipeline.R compares this
# against the value stamped into pipeline_config.rds and invalidates the
# file-existence cache on a mismatch, so a stale Phase-1 output can never be
# silently reused after the metrics change.
PIPELINE_VERSION <- "2.0.0"


# --- NULL-coalescing operator, used throughout for config defaults ----------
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


# --- Reading CSVs without destroying identifiers ----------------------------
# read.csv() type-converts, so a column of purely numeric sample names such as
# "6865" is silently returned as <integer>. Two failure modes follow:
#
#   1. a join against the same IDs held as <character> fails outright with
#      "Can't join x$Sample_ID with y$Sample_ID due to incompatible types"
#   2. worse, leading zeros are destroyed - "007" becomes 7 - so an ID read from
#      one file can no longer be matched to the same ID read from another, and
#      that failure is SILENT
#
# Sample and variety names arrive from the header of the counts file (always
# character) and from metadata (type-converted), so the two sides of a join can
# easily disagree. Every read of a file carrying identifiers goes through this.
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


# --- Reading a matrix whose ROW NAMES are identifiers -----------------------
# read.csv(row.names = 1) type-converts the row-name column as well, so a
# genotype or distance matrix whose rows are sample IDs comes back with "00042"
# turned into 42. Nothing errors - the ID simply no longer matches the same
# sample read from anywhere else, and the failure surfaces much later as
# "subscript out of bounds".
#
# write.csv() emits an empty first header field for the row-name column, so the
# header is not ragged and colClasses can be applied positionally.
read_matrix_ids_as_character <- function(path, ...) {

  header_line <- readLines(path, n = 1, warn = FALSE)
  n_fields <- length(scan(text = header_line, what = "", sep = ",",
                          quiet = TRUE, quote = "\""))

  col_classes <- c("character", rep(NA, max(n_fields - 1, 0)))

  utils::read.csv(path, row.names = 1, check.names = FALSE,
                  colClasses = col_classes, ...)
}


# --- Read a square distance matrix, preserving identifiers ------------------
read_square_matrix <- function(path, ...) {
  m <- as.matrix(read_matrix_ids_as_character(path, ...))
  colnames(m) <- rownames(m)
  m
}


# =============================================================================
# SECTION 1: SMALL SHARED HELPERS
# =============================================================================

# --- Is this data source carrying real read depth? --------------------------
# Everything depth-dependent in the pipeline routes through this one predicate,
# so there is a single place to reason about format differences.
is_count_data <- function(data_format) {
  identical(data_format, "counts")
}


# --- Total read depth per locus per sample ----------------------------------
# Zero depth means "no data", which we represent as NA from here on so that it
# propagates correctly into every downstream mask.
locus_depth <- function(ref_counts, alt_counts) {
  depth <- as.matrix(ref_counts) + as.matrix(alt_counts)
  depth[depth == 0] <- NA
  depth
}


# --- Allele fraction matrix (loci x samples) --------------------------------
# The alternate-allele fraction is the quantitative signal that bulked and
# admixed samples actually live in, so it is computed once here and reused by
# the AF distance, the diversity estimator and the mixture fit.
#
# min_depth : loci below this depth are set to NA for this purpose only
# shrink    : apply a Jeffreys (Beta(0.5, 0.5)) posterior mean instead of the
#             raw ratio. This pulls low-depth loci gently toward 0.5 rather than
#             letting a 1-read locus assert a fraction of exactly 0 or 1.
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

  # Enforce the depth floor after the ratio, so shrinkage is not undone.
  p_alt[is.na(depth) | depth < min_depth] <- NA

  p_alt
}


# --- Count of loci shared by each pair of samples ---------------------------
# Returned as a samples x samples integer matrix. Used to blank out pairs whose
# overlap is too small for any distance to be trustworthy.
#
# mask_loci_by_sample : logical matrix, loci x samples, TRUE where called
pairwise_overlap <- function(mask_loci_by_sample) {
  crossprod(mask_loci_by_sample * 1)
}


# --- Blank out pairs with insufficient shared data --------------------------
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


# --- Make a distance matrix safe for hclust() -------------------------------
# The overlap floor deliberately sets low-information pairs to NA, but hclust()
# cannot accept NA and fails with the opaque
#     "NA/NaN/Inf in foreign function call (arg 10)".
#
# Those pairs are given the largest OBSERVED distance instead. That is the
# conservative reading of "we cannot tell how similar these two are": the pair is
# pushed as far apart as anything in the panel, so such samples attach near the
# root of the tree, are never proposed as synonyms, and are visually obvious.
#
# Only clustering and plotting use this. The SCORES keep their NAs, so a farmer
# sample with too little overlap still reports NA rather than a fabricated
# distance, and simply does not contribute to the consensus.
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


# =============================================================================
# SECTION 2: NEI'S STANDARD GENETIC DISTANCE (pairwise-complete)
# =============================================================================
# D = -ln(I),  I = J_xy / sqrt(J_x * J_y)
#
# The correction relative to earlier versions of the pipeline is that J_x and
# J_y are now restricted to the loci SHARED with the partner sample, exactly as
# J_xy already was. Implemented with three crossproducts:
#
#   A = p_alt (NA -> 0), B = p_ref (NA -> 0), M = 1/0 called-indicator
#   J_xy[i,j] = sum over shared loci of (p_alt_i*p_alt_j + p_ref_i*p_ref_j)
#   S[i,j]    = sum over shared loci of (p_alt_i^2  + p_ref_i^2 )   <- J_x
#   S[j,i]                                                          <- J_y
#
# Because A and B are zero wherever a sample is uncalled, the product with the
# partner's mask automatically restricts each sum to the shared locus set.
# =============================================================================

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

  # Zero-filling is what makes the crossproducts pairwise-complete.
  A <- p_alt; A[!called] <- 0
  B <- p_ref; B[!called] <- 0
  M <- called * 1

  J_xy <- crossprod(A) + crossprod(B)
  S    <- crossprod(A^2 + B^2, M)

  denom <- sqrt(S * t(S))

  I <- J_xy / denom
  I[!is.finite(I)] <- NA

  # pmax() rather than an additive epsilon: a pair sharing no alleles at all
  # would otherwise produce -log(0) = Inf and poison every summary statistic.
  D <- -log(pmax(I, eps))

  # Tiny negatives are floating-point noise around identical samples.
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


# =============================================================================
# SECTION 3: IDENTITY BY STATE (on un-imputed genotypes)
# =============================================================================
# snpgdsIBS() is already pairwise-complete internally, so the only change that
# was needed here is WHAT we feed it: the un-imputed 0/1/2 matrix rather than
# snpReady's mean-imputed M.clean.
#
# geno : samples x markers, values 0 / 1 / 2, NA for uncalled
# =============================================================================

calc_ibs_distance <- function(geno,
                              work_dir,
                              min_overlap_frac = 0.3,
                              sample_ids       = NULL,
                              verbose          = TRUE) {

  if (verbose) cat("    - IBS distance (un-imputed genotypes)...\n")

  geno <- as.matrix(geno)
  if (is.null(sample_ids)) sample_ids <- rownames(geno)

  geno <- geno[sample_ids, , drop = FALSE]

  # Called unqualified, matching the rest of the pipeline: the install_and_load_*
  # helpers attach SNPRelate before any of this runs. The explicit check turns a
  # confusing "object not found" into an actionable message.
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

  ibs_res <- snpgdsIBS(gds, autosome.only = FALSE, verbose = FALSE)

  # Label from the sample.id carried on the RETURNED object, never from the
  # requested order: snpgdsIBS() reports in the GDS internal order, and
  # labelling from the wrong vector silently transposes sample identities.
  D <- 1 - ibs_res$ibs
  dimnames(D) <- list(ibs_res$sample.id, ibs_res$sample.id)

  D[!is.na(D) & D < 0] <- 0
  diag(D) <- 0

  # Restore the caller's ordering so every metric returns matrices in the same
  # row/column order.
  D <- D[rownames(geno), rownames(geno), drop = FALSE]

  mask <- t(!is.na(geno))   # loci x samples, to match pairwise_overlap()

  apply_overlap_floor(
    dist_matrix      = D,
    overlap_counts   = pairwise_overlap(mask),
    n_loci_total     = ncol(geno),
    min_overlap_frac = min_overlap_frac
  )
}


# =============================================================================
# SECTION 4: ALLELE-FRACTION DISTANCE (depth-invariant)
# =============================================================================
# d(i,j) = mean over shared loci of |p_alt_i - p_alt_j|
#
# WHY THIS CHANGED
# ----------------
# The previous formulation differenced raw COUNTS:
#     (|ref_i - ref_j| + |alt_i - alt_j|) / (ref_i + alt_i + ref_j + alt_j)
# When both samples have the same depth D at a locus that reduces EXACTLY to
# |p_alt_i - p_alt_j|, which is the intended quantity. But when depths differ
# and the genotypes are IDENTICAL it reduces to |d_i - d_j| / (d_i + d_j):
# two hom-ref samples at depths 100 and 10 scored 0.82 dissimilarity. A locus
# missing in one sample scored 1.0.
#
# Converting to fractions before differencing preserves the intended behaviour
# in the balanced case and removes the depth term everywhere else. The metric is
# bounded in [0, 1].
#
# NOTE: this shifts the AF scale downward, so AF thresholds must be re-derived.
# =============================================================================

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

  # Loop over the (usually smaller) reference side and vectorise across the
  # other side. The mean absolute difference is an L1 norm, so it cannot be
  # expressed as a matrix product - but one pass per column is far cheaper than
  # the scalar double loop this replaces.
  for (j in seq_along(cols_b)) {

    diff_mat <- abs(P_a - P_b[, j])
    shared   <- !is.na(diff_mat)
    n_shared <- colSums(shared)

    vals <- colSums(diff_mat, na.rm = TRUE) / n_shared
    vals[n_shared < floor_n] <- NA

    D[, j] <- vals
  }

  # Self-comparisons are exactly zero by definition.
  same <- intersect(cols_a, cols_b)
  if (length(same) > 0) D[cbind(same, same)] <- 0

  D
}


# =============================================================================
# SECTION 5: WITHIN-SAMPLE ALLELIC DIVERSITY
# =============================================================================
# For a locus with depth d and k alternate reads:
#
#     h = 2 * k * (d - k) / (d * (d - 1)),   requires d >= 2
#
# This is the unbiased estimator of 2p(1-p): its expectation equals the true
# value at ANY depth >= 2, because the binomial sampling noise cancels
# analytically. It is the probability that two randomly drawn reads at that
# locus differ.
#
# WHY NOT CALLED HETEROZYGOSITY
# -----------------------------
# The previous approach called a locus heterozygous when the allele fraction
# fell in [0.2, 0.8] at depth >= 5. That makes the statistic a function of
# coverage: a true heterozygote at depth 5 has a 2*0.5^5 ~ 6% chance of yielding
# 0 or 5 alternate reads and being scored homozygous, rising to 25% at depth 3.
# Lower-depth samples therefore showed systematically lower apparent Ho -
# allelic dropout masquerading as genuine homozygosity. The window also
# interacted non-monotonically with depth (1/5 = 0.20 counts as het, 1/6 = 0.167
# does not), and because the denominator only counted loci above the depth
# floor, each sample was scored on a different locus set.
#
# WHAT THE NUMBER MEANS, AND ITS RANGE
# ------------------------------------
# The reported value is the mean of 2p(1-p) over loci, i.e. the probability that
# two randomly drawn alleles at a random locus differ. Its maximum is therefore
# 0.5 (reached when every locus sits at allele frequency 0.5), NOT 1.0.
#
# For a single individual it is 0.5 x observed heterozygosity. For a BULKED
# sample it is the allelic diversity of the pool, which is the more meaningful
# quantity - but it CANNOT distinguish "every plant heterozygous" from "a
# population at allele frequency 0.5".
#
# A NOTE ON THE NAME
# ------------------
# The reported column is called Adjusted_Ho, because that is what it replaces in
# practice and how it is read by users of the output. Be aware when writing
# methods text that the quantity is formally gene diversity / expected
# heterozygosity under Hardy-Weinberg at the sample's own allele fractions, not
# an observed heterozygosity with a correction applied. The legacy
# Heterozygosity_Ho column is the true observed-genotype statistic, and it is the
# depth-confounded one; this is the depth-invariant replacement for it.
#
# TWO INPUT FORMATS, ONE SCALE
# ----------------------------
# exact_genotype = FALSE (true counts):
#   reads ARE random draws, so the two-read estimator above is used and the
#   sampling noise cancels analytically.
#
# exact_genotype = TRUE (numeric 0/1/2 converted to synthetic counts):
#   the "reads" are not draws - the allele fraction is KNOWN exactly (0, 0.5 or
#   1), so the plug-in value 2p(1-p) is exact and no estimator is required. This
#   yields 0.5 at a heterozygous locus and 0 at either homozygote, so the mean
#   is 0.5 x Ho.
#
# The branch is NOT cosmetic. Applying the two-read formula to synthetic counts
# would return 1 (not 0.5) at a heterozygous locus, because at depth 2 a single
# realisation of an unbiased estimator can exceed the quantity's own maximum.
# That would put numeric input on a 0-1 scale while count input sat on 0-0.5,
# and any threshold expressed in diversity units - diversity_tolerance in the
# state cascade above all - would silently mean two different things depending
# on the input format.
# =============================================================================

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

    # The (d - 1) denominator makes depth 2 the hard mathematical floor.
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


# =============================================================================
# SECTION 6: PER-SAMPLE TECHNICAL QC
# =============================================================================
# Low call rate and low depth mimic both "complex mixture" and "likely novel",
# so these columns are what stop a technical failure being reported as biology.
# =============================================================================

calc_sample_qc <- function(ref_counts,
                           alt_counts,
                           data_format) {

  ref_counts <- as.matrix(ref_counts)
  alt_counts <- as.matrix(alt_counts)

  depth <- ref_counts + alt_counts

  # The !is.na() term is essential, not defensive. DArT counts report an
  # uncalled locus as 0/0, but numeric 0/1/2 input converts a missing genotype
  # to NA counts - and "NA > 0" is NA, so colSums() would return NA for every
  # sample and every QC flag would silently come back "OK".
  called <- !is.na(depth) & depth > 0

  n_loci    <- colSums(called)
  call_rate <- n_loci / nrow(ref_counts)

  # Depth is only a real measurement for count data. For synthetic counts every
  # called locus has depth 2 by construction, so reporting it would invite a
  # meaningless comparison.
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


# --- Turn the QC numbers into a single actionable flag ----------------------
# Thresholds are expressed RELATIVE to the panel, so the same settings work
# across crops, platforms and marker counts.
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
  flag[low_call] <- "LOW_CALL_RATE"   # takes precedence: it is the root cause

  qc_df$QC_Flag <- flag
  qc_df
}


# =============================================================================
# SECTION 7: VARIETY-LEVEL AGGREGATION
# =============================================================================
# Assignment used to be 1-NN to a single reference SAMPLE, so one poor-quality
# replicate could capture a call and ties broke on column order. Aggregating to
# the representative label first is both less noisy and the unit that
# classification actually reports.
#
# The MEDIAN is the default: reference replicates are meant to be the same
# material, so a robust centre is appropriate and one bad replicate cannot drag
# the variety toward every farmer sample.
# =============================================================================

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

  # vapply drops to a vector when the matrix has a single row.
  if (!is.matrix(out)) {
    out <- matrix(out, nrow = nrow(dist_matrix),
                  dimnames = list(rownames(dist_matrix), names(groups)))
  }

  out[!is.finite(out)] <- NA
  out
}


# --- How many reference samples back each label? ---------------------------
label_replicate_counts <- function(label_map) {
  tab <- table(label_map$representative_label)
  data.frame(
    representative_label = names(tab),
    N_Reference_Samples  = as.integer(tab),
    stringsAsFactors     = FALSE
  )
}


# =============================================================================
# SECTION 8: TWO-COMPONENT MIXTURE GEOMETRY
# =============================================================================
# Given only three distances - sample-to-best (d1), sample-to-second (d2), and
# best-to-second (D) - the position of the sample projected onto the line
# joining the two references is available in closed form:
#
#     x     = (d1^2 - d2^2 + D^2) / (2D)      distance from R1 along the axis
#     share = x / D                           share attributable to R2
#     h     = sqrt(d1^2 - x^2)                perpendicular offset from the axis
#
# share answers "how much of this sample looks like the runner-up variety" and
# is directly readable as a mixing proportion. h answers "is a two-component
# model appropriate at all" - a large offset means the sample is not a mixture
# of THESE two references (three-way, or genuinely novel).
#
# This works for every metric including external pipelines, because it needs
# only distances. It is approximate: Nei's D is log-transformed and therefore
# not Euclidean, so treat share as an indication rather than a measurement. The
# least-squares fit on allele fractions (Section 9) is the rigorous version
# where count data is available.
# =============================================================================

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


# =============================================================================
# SECTION 9: LEAST-SQUARES TWO-COMPONENT UNMIXING (count data only)
# =============================================================================
# Model: p_sample ~ pi * p_R1 + (1 - pi) * p_R2, fitted over loci where the two
# reference profiles genuinely differ. Closed-form least squares:
#
#     pi_hat = sum((p_s - p_R2)(p_R1 - p_R2)) / sum((p_R1 - p_R2)^2)
#
# Returns the fitted share of the SECOND component (1 - pi_hat) for consistency
# with mixture_geometry(), the residual RMSE, and the dispersion of the observed
# fractions around the fit.
#
# DISPERSION IS THE DISCRIMINATOR
# -------------------------------
# A uniform heterozygous population (an F1 hybrid) sits tightly at the fitted
# value locus by locus. A physical bulk of two varieties adds plant-sampling
# variance on top of read noise, so it is visibly overdispersed. This is the one
# statistic that separates real internal heterogeneity from physical mixture -
# and it requires genuine dosage information, so it is NA for numeric input.
# =============================================================================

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
    share      = 1 - pi_hat,                       # share of the SECOND component
    rmse       = sqrt(mean(resid^2)),
    dispersion = stats::sd(resid),
    n_loci     = as.integer(n_use)
  )
}


# =============================================================================
# SECTION 10: SCALE STANDARDISATION ACROSS METRICS
# =============================================================================
# Nei, IBS, AF and any external metric have different units AND different noise
# floors - the distance between two replicates of the same variety is not zero.
# A raw ratio such as d2/d1 is scale-free under rescaling but NOT floor-free:
# with floor f the ratio becomes (f + c)/(f + b), which compresses toward 1 as
# f grows. AF has the largest floor, so AF ratios cluster near 1 regardless of
# biology, and a single robustness threshold cannot serve all metrics.
#
# Match_Quality places the observed distance on a 0-1 scale anchored by the
# panel's own statistics:
#     1 = as close as a replicate of itself   (d0, from leave-one-out)
#     0 = as far as a typical unrelated variety (d_between)
# =============================================================================

standardise_match_quality <- function(distance, d0, d_between) {

  if (is.na(d0) || is.na(d_between) || d_between <= d0) {
    return(rep(NA_real_, length(distance)))
  }

  q <- (d_between - distance) / (d_between - d0)
  pmin(pmax(q, 0), 1)
}


# =============================================================================
# SECTION 11: HARVESTING EXTERNAL REFERENCE-BY-REFERENCE MATRICES
# =============================================================================
# The new separation and mixture columns need a reference-versus-reference
# distance in the SAME metric to supply the denominator D. For external
# pipelines the pipeline cannot compute that itself.
#
# If the external long-format file already contains reference-vs-reference
# pairs, they were previously read and then discarded by the farmer/reference
# filter in script 03. This harvests them instead.
#
# ABSENCE IS NOT AN ERROR. When no reference block is present the external
# pipeline behaves exactly as it does today: assignment, thresholds and tiers
# all work, and only the geometry columns are NA.
# =============================================================================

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

  # A handful of incidental self-pairs is not a reference block.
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

  # Mirror wherever only one direction was supplied.
  lower_missing <- is.na(D) & !is.na(t(D))
  D[lower_missing] <- t(D)[lower_missing]
  diag(D) <- 0

  D
}


# =============================================================================
# SECTION 12: LABEL-LEVEL COLLAPSE OF A SQUARE REFERENCE MATRIX
# =============================================================================
# Produces the label x label distance matrix that supplies D for the separation
# geometry. The median over cross-label sample pairs is used, to match the
# aggregation applied to farmer scores.
# =============================================================================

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
        # Within a label, use only the off-diagonal (true replicate pairs).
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
