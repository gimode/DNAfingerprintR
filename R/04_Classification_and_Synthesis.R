# ==============================================================================
# SCRIPT: 04_Classification_and_Synthesis.R
# ==============================================================================
# Author: Bioinformatics Analyst
#
# OBJECTIVE:
# 1. Resolves thresholds (numeric, "median", "permissive", "calibrated",
#    "per_variety") and classifies each farmer sample.
# 2. Computes the best-vs-second separation, the estimated second-component
#    share, and the off-axis residual - all on scales comparable across metrics.
# 3. Merges within-sample diversity, its excess over the assigned bin, reference
#    panel quality, and technical QC.
# 4. Assigns a Sample_State from the combined evidence, and a Confidence that
#    accounts for what the reference panel can actually support.
# 5. Generates diagnostic dendrograms and pipeline health visualisations.
#
# CLASSIFICATION SCHEME (4 Tiers / 8 Categories)
# The two axes are (a) AGREEMENT of the pipelines on the nearest reference
# variety, and (b) whether that match PASSES the distance threshold. The tiers
# map onto three real-world outcomes for bulked farmer samples:
#   Tier 1  Clear Match          -> pure / near-pure known variety
#   Tier 2  Predominant Match    -> mixture with one dominant known variety
#   Tier 3  Likely Novel         -> consistent identity, but absent from panel
#   Tier 4  Complex / Unassignable -> no dominant component
# Within each tier the "(Weak)" suffix marks the lower-confidence variant of the
# same outcome (e.g. one pipeline dissenting or below threshold).
#
# SEPARATION OF CONCERNS
# ----------------------
# Tier and Category remain PURE statements about pipeline agreement and
# threshold passing - their meaning is unchanged from previous versions, so any
# existing downstream filter still works. Reference-panel weakness and technical
# QC problems are expressed in Confidence, Downgrade_Reason and Sample_State
# instead of being folded into the tier.
# ==============================================================================


# ==============================================================================
# SECTION 1: LIBRARIES & LOADING
# ==============================================================================

install_and_load_classification_packages <- function() {
  cat("--- Loading packages ---\n")
  required_packages <- c(
    "tidyverse", "mclust", "ggplot2", "ggrepel",
    "UpSetR", "ape", "dendextend", "RColorBrewer", "knitr"
  )

  for (pkg in required_packages) {
    if (!require(pkg, character.only = TRUE)) {
      install.packages(pkg)
      library(pkg, character.only = TRUE)
    }
  }
}


# --- Load one optional CSV, returning NULL rather than failing ---------------
read_optional_csv <- function(path, label) {
  if (file.exists(path)) {
    cat(paste0("  - Loaded ", label, ".\n"))
    return(read_csv_ids_as_character(path))
  }
  cat(paste0("  - NOTE: ", label, " not found; dependent columns will be NA.\n"))
  NULL
}


# --- Load a square matrix written with row names -----------------------------
read_optional_matrix <- function(path) {
  if (!file.exists(path)) return(NULL)
  read_square_matrix(path)
}


# ==============================================================================
# SECTION 2: THRESHOLD RESOLUTION
# ==============================================================================
# Modes:
#   <numeric>     use exactly this value
#   "median"      Typical_Threshold_Median      from script 02
#   "permissive"  Permissive_Threshold_Percentile from script 02
#   "calibrated"  Threshold_at_5pct_FNR         from script 02's LOO calibration
#   "per_variety" the shrunk, neighbour-capped per-bin threshold from script 01
#
# "per_variety" is the only mode that is not a single number: each bin carries
# its own threshold, so a tight inbred gets a tight one and a diffuse OPV
# reference gets a wider one - but never wider than half the distance to its
# nearest neighbouring bin.
# ==============================================================================

resolve_threshold <- function(p_name, config, suggestions_df, signatures_df) {

  raw_thresh <- config$thresholds[[p_name]]

  blank <- list(mode = "default", value = 0.05, per_label = NULL)

  # --- Numeric wins outright ---------------------------------------------
  if (!is.null(raw_thresh) && !is.character(raw_thresh)) {
    return(list(mode = "config", value = as.numeric(raw_thresh), per_label = NULL))
  }

  if (is.null(raw_thresh)) {
    warning(paste("Threshold missing for", p_name, ". Defaulting to 0.05"))
    return(blank)
  }

  keyword <- tolower(trimws(as.character(raw_thresh)))

  # --- Per-bin thresholds from the reference signatures -------------------
  if (keyword == "per_variety") {

    if (is.null(signatures_df) || !("threshold_variety" %in% colnames(signatures_df))) {
      warning(paste("per_variety requested for", p_name,
                    "but Reference_Signatures.csv lacks threshold_variety. Defaulting to 0.05"))
      return(blank)
    }

    sig_p <- signatures_df[signatures_df$Pipeline == p_name, ]
    if (nrow(sig_p) == 0) {
      warning(paste("No signature rows for", p_name, ". Defaulting to 0.05"))
      return(blank)
    }

    per_label <- sig_p %>%
      group_by(representative_label) %>%
      summarise(threshold = suppressWarnings(median(threshold_variety, na.rm = TRUE)),
                .groups = "drop")

    fallback <- median(per_label$threshold, na.rm = TRUE)

    return(list(
      mode      = "per_variety",
      value     = fallback,          # used for any bin without its own value
      per_label = setNames(per_label$threshold, per_label$representative_label)
    ))
  }

  # --- Global keywords ---------------------------------------------------
  if (is.null(suggestions_df) || nrow(suggestions_df) == 0) {
    warning(paste("Suggestions file missing for auto-lookup. Defaulting", p_name, "to 0.05"))
    return(blank)
  }

  val_row <- suggestions_df[suggestions_df$Pipeline == p_name, ]
  if (nrow(val_row) == 0) {
    warning(paste("No threshold suggestion row for", p_name, ". Defaulting to 0.05"))
    return(blank)
  }

  value <- switch(keyword,
    "median"     = val_row$Typical_Threshold_Median[1],
    "permissive" = val_row$Permissive_Threshold_Percentile[1],
    "calibrated" = if ("Threshold_at_5pct_FNR" %in% colnames(val_row)) {
                     val_row$Threshold_at_5pct_FNR[1]
                   } else NA_real_,
    NA_real_
  )

  if (is.na(value)) {
    warning(paste("Threshold keyword '", keyword, "' unavailable for ", p_name,
                  ". Defaulting to 0.05", sep = ""))
    return(blank)
  }

  list(mode = keyword, value = as.numeric(value), per_label = NULL)
}


# ==============================================================================
# SECTION 3: PER-PIPELINE SCORING AT BIN LEVEL
# ==============================================================================
# For every farmer sample this produces the best and second-best BIN, the
# normalised separation between them, the estimated share of the second
# component, the off-axis residual, and Match_Quality.
#
# WHY THE OLD RATIO WAS NOT ENOUGH
# --------------------------------
# Robustness_Ratio = d2 / d1 is scale-free under rescaling but not floor-free.
# Each metric has a noise floor f (two replicates are not at distance zero), so
# the ratio behaves as (f + c) / (f + b) and compresses toward 1 as f grows.
# Allele Fraction has the largest floor, so its ratios clustered near 1 and it
# was flagged "Closely Related" almost regardless of biology - which is why one
# robustness_threshold could not serve all metrics.
#
# Separation = (d2 - d1) / D(bin1, bin2) is dimensionless, bounded in [0, 1] by
# the triangle inequality, and comparable across metrics by construction. It
# also answers the question that matters: is the sample closer to bin 1 than to
# bin 2 by an amount that is MEANINGFUL given how different those two bins
# actually are? A near-synonym pair has a small D, so a small raw gap is
# correctly attributed to the reference panel rather than to the sample.
# ==============================================================================

score_pipeline_at_bin_level <- function(p_name, bin_scores, label_matrix,
                                       thresh_spec, constants_row) {

  wide <- bin_scores %>%
    select(Farmer_Sample_ID, Representative_Label, Distance) %>%
    filter(!is.na(Distance))

  if (nrow(wide) == 0) return(NULL)

  ranked <- wide %>%
    group_by(Farmer_Sample_ID) %>%
    arrange(Distance, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>%
    filter(rank <= 2) %>%
    ungroup()

  best <- ranked %>%
    filter(rank == 1) %>%
    select(Farmer_Sample_ID, Bin_Best = Representative_Label, d1 = Distance)

  second <- ranked %>%
    filter(rank == 2) %>%
    select(Farmer_Sample_ID, Bin_Second = Representative_Label, d2 = Distance)

  out <- best %>% left_join(second, by = "Farmer_Sample_ID")

  # --- Between-bin distance, the denominator for the geometry -------------
  out$D_between <- NA_real_
  if (!is.null(label_matrix)) {
    ok <- !is.na(out$Bin_Best) & !is.na(out$Bin_Second) &
          out$Bin_Best   %in% rownames(label_matrix) &
          out$Bin_Second %in% colnames(label_matrix)
    if (any(ok)) {
      out$D_between[ok] <- label_matrix[cbind(out$Bin_Best[ok], out$Bin_Second[ok])]
    }
  }

  out$Separation <- ifelse(
    !is.na(out$D_between) & out$D_between > 0,
    pmin(pmax((out$d2 - out$d1) / out$D_between, 0), 1),
    NA_real_
  )

  geom <- mixture_geometry(out$d1, out$d2, out$D_between)
  out$Second_Share <- geom$share
  out$Offaxis      <- geom$offaxis

  # --- Legacy ratio, retained for continuity -----------------------------
  # The 999 sentinel is replaced by NA so that numeric summaries behave.
  out$Robustness_Ratio <- ifelse(
    !is.na(out$d2) & !is.na(out$d1) & out$d1 > 0,
    round(out$d2 / out$d1, 2),
    NA_real_
  )

  # --- Match_Quality on a common 0-1 scale ------------------------------
  if (!is.null(constants_row) && nrow(constants_row) == 1) {
    out$Match_Quality <- round(standardise_match_quality(
      out$d1,
      constants_row$d0_replicate_floor[1],
      constants_row$d_between_typical[1]
    ), 3)
  } else {
    out$Match_Quality <- NA_real_
  }

  # --- Thresholds -------------------------------------------------------
  if (identical(thresh_spec$mode, "per_variety") && !is.null(thresh_spec$per_label)) {
    per <- thresh_spec$per_label[out$Bin_Best]
    per[is.na(per)] <- thresh_spec$value
    out$Threshold_Used <- as.numeric(per)
  } else {
    out$Threshold_Used <- thresh_spec$value
  }

  out$Threshold_Source <- thresh_spec$mode
  out$Pass_Bool <- !is.na(out$d1) & out$d1 <= out$Threshold_Used
  out$Pipeline  <- p_name

  out
}


# ==============================================================================
# SECTION 3b: CONSENSUS-COHERENT GEOMETRY
# ==============================================================================
# Every column produced here describes the sample RELATIVE TO ITS CONSENSUS BIN.
# Only the pipelines that actually chose that bin may therefore contribute.
#
# WHY THIS RESTRICTION EXISTS
# ---------------------------
# A pipeline that nominated a different variety has a (best, second-best) pair
# describing a completely different comparison. Pooling it in meant a sample
# could be reported with a runner-up bin that no agreeing pipeline had ever
# proposed, and with a separation measured against a bin pair unrelated to the
# assigned one. On a 4-pipeline run with one dissenter this affected every
# "(Weak)" and every Tier 2 sample.
#
# WHEN THERE IS NO CONSENSUS BIN (Tier 4: "None" / "Unassigned")
#   Separation and Second_Component_Label are NA - there is no bin for them to
#   be relative to, and reporting a number would be false precision.
#   Second_Component_Share, Offaxis_Ratio and Match_Quality fall back to every
#   contributing pipeline, because "how far between two references does this sit"
#   remains meaningful without an agreed identity, and the sample-state cascade
#   depends on it to recognise complex mixtures. Consensus_Label tells you which
#   of the two regimes produced any given row, so no extra column is needed.
#
# This function is the SINGLE definition of that summary. Script 04 calls it
# with its own consensus; handover_preprocessing.R calls it with a consensus
# re-derived after dropping a pipeline. Neither one reimplements it.
# ==============================================================================

summarise_consensus_geometry <- function(report, active, consensus_label) {

  n <- nrow(report)

  # Which pipelines back the consensus label, per sample?
  label_mat <- as.matrix(report[, paste0("Label_", active), drop = FALSE])

  agree_mat <- matrix(FALSE, nrow = n, ncol = length(active))
  for (j in seq_along(active)) {
    agree_mat[, j] <- !is.na(label_mat[, j]) & label_mat[, j] == consensus_label
  }

  has_bin <- !is.na(consensus_label) &
             !(consensus_label %in% c("None", "Unassigned"))

  # Pull a per-pipeline block, tolerating columns an external pipeline omits.
  grab <- function(prefix) {
    cols <- paste0(prefix, active)
    m <- matrix(NA, nrow = n, ncol = length(cols))
    have <- cols %in% colnames(report)
    if (any(have)) m[, have] <- as.matrix(report[, cols[have], drop = FALSE])
    m
  }

  # strict = TRUE   -> NA when there is no consensus bin
  # strict = FALSE  -> pool across every contributing pipeline instead
  reduce_rows <- function(m, fun, strict) {
    vapply(seq_len(n), function(i) {

      use <- if (has_bin[i]) {
        agree_mat[i, ]
      } else if (strict) {
        rep(FALSE, ncol(m))
      } else {
        rep(TRUE, ncol(m))
      }

      x <- suppressWarnings(as.numeric(m[i, use]))
      x <- x[!is.na(x)]
      if (length(x) == 0) NA_real_ else fun(x)

    }, numeric(1))
  }

  nxt <- grab("Next_")

  # Runner-up bin: whichever bin the agreeing pipelines most often nominate.
  # Because an agreeing pipeline's second-best is by construction NOT its own
  # best, this can never return the consensus bin itself.
  second_label <- vapply(seq_len(n), function(i) {
    if (!has_bin[i]) return(NA_character_)
    x <- as.character(nxt[i, agree_mat[i, ]])
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_character_)
    names(sort(table(x), decreasing = TRUE))[1]
  }, character(1))

  data.frame(
    # The minimum is used for quality and separation: a call is only as
    # trustworthy as the least convinced metric that supports it.
    Match_Quality          = round(reduce_rows(grab("MatchQuality_"), min,    FALSE), 3),
    Separation             = round(reduce_rows(grab("Separation_"),   min,    TRUE),  3),
    Second_Component_Label = second_label,
    Second_Component_Share = round(reduce_rows(grab("SecondShare_"), median, FALSE), 3),
    Offaxis_Ratio          = round(reduce_rows(grab("Offaxis_"),     median, FALSE), 3),
    stringsAsFactors       = FALSE
  )
}


# ==============================================================================
# SECTION 4: CONSENSUS TIER LOGIC (4-Tier / 8-Category)
# ==============================================================================
# Returns, per sample:
#   Consensus_Label           - the agreed representative label ("None" if no majority)
#   Tier                      - "Tier 1".."Tier 4"
#   Category                  - one of the 8 scenario-aligned labels
#   N_Pipelines_Contributing  - number of pipelines that returned a (non-NA) call
#   N_Pipelines_Agreeing      - how many of those chose the consensus label
#
# N_Pipelines_Contributing is reported so that a call built from, say, 2 of 3
# pipelines is distinguishable from a full 3-of-3 agreement: "unanimous" is
# always relative to the pipelines that actually contributed.
# ==============================================================================

calculate_tier <- function(pass_vector, label_vector) {

  valid_indices <- !is.na(label_vector)

  # No pipeline returned a usable call -> Unassignable with zero contributors.
  if (sum(valid_indices) == 0) {
    return(list(
      Consensus_Label = "Unassigned",
      Tier = "Tier 4",
      Category = "Unassignable",
      N_Pipelines_Contributing = 0,
      N_Pipelines_Agreeing = 0
    ))
  }

  labels <- label_vector[valid_indices]
  passes <- pass_vector[valid_indices]
  passes[is.na(passes)] <- FALSE

  total_pipelines <- length(labels)   # contributing (non-NA) pipelines only
  pass_count <- sum(passes)

  label_counts <- sort(table(labels), decreasing = TRUE)
  top_label <- names(label_counts)[1]
  agreement_count <- as.integer(label_counts[1])

  is_unanimous <- agreement_count == total_pipelines
  has_majority <- agreement_count > (total_pipelines / 2)

  all_passed <- pass_count == total_pipelines
  all_failed <- pass_count == 0

  tier <- "Unknown"
  category <- "Unknown"
  consensus_label <- top_label

  if (is_unanimous) {
    # ---- All contributing pipelines agree on the variety ----
    if (all_failed) {
      # Consistent identity, but every pipeline is beyond threshold:
      # strong evidence of a variety not represented in the reference panel.
      tier <- "Tier 3"; category <- "Likely Novel"
    } else if (all_passed) {
      # Clean, confirmed identification.
      tier <- "Tier 1"; category <- "Clear Match"
    } else {
      # Agreed identity, but at least one pipeline falls below threshold.
      tier <- "Tier 1"; category <- "Clear Match (Weak)"
    }
  } else if (has_majority) {
    # ---- A strict majority (but not all) agree on the variety ----
    if (all_failed) {
      # Majority agree on a nearest variety, but all fail threshold:
      # tentative novel type.
      tier <- "Tier 3"; category <- "Likely Novel (Weak)"
    } else if (all_passed) {
      # Dominant variety present and every pipeline passes.
      tier <- "Tier 2"; category <- "Predominant Match"
    } else {
      # Dominant variety present, but at least one pipeline below threshold.
      tier <- "Tier 2"; category <- "Predominant Match (Weak)"
    }
  } else {
    # ---- No majority: pipelines disagree on the nearest variety ----
    consensus_label <- "None"
    agreement_count <- agreement_count   # kept for reporting

    # Strict ">50% pass" splits the two Tier-4 outcomes. Using ">" (not ">=")
    # means an even split (e.g. 2 pass / 2 fail) resolves to "Unassignable",
    # matching the written definition that a Complex Mixture requires MORE than
    # half of the pipelines to pass.
    if (pass_count > (total_pipelines / 2)) {
      # Close to several references, methods disagree, but mostly passing:
      # a complex mixture with no single dominant component.
      tier <- "Tier 4"; category <- "Complex Mixture"
    } else {
      # Disagreement and mostly failing: no usable assignment.
      tier <- "Tier 4"; category <- "Unassignable"
    }
  }

  list(
    Consensus_Label = consensus_label,
    Tier = tier,
    Category = category,
    N_Pipelines_Contributing = total_pipelines,
    N_Pipelines_Agreeing = agreement_count
  )
}


# ==============================================================================
# SECTION 5: SAMPLE STATE CASCADE
# ==============================================================================
# Eight biologically meaningful states, evaluated in a fixed order. Technical
# quality is checked FIRST, because a failed sample imitates a complex mixture
# and a novel variety equally well - without that gate the schema confidently
# reports a pipetting problem as biology.
#
# READING THE STATES ACROSS CROPS
#   Bean (autogamous, near-homozygous references): the diversity axis is close
#     to a switch. Elevated diversity means physical mixture or seed-lot
#     contamination, since expected diversity sits at the error floor. State 4
#     essentially does not occur.
#   Maize: expected diversity spans inbred ~0, F1 moderate but concentrated at
#     specific loci, OPV and landrace high and diffuse. Absolute diversity is
#     nearly uninformative, which is why Diversity_Excess (relative to the
#     ASSIGNED bin) is the column that carries the signal.
#
# HONEST LIMIT
#   From a single pooled sample, "every plant heterozygous" (F1) and "a
#   population at allele frequency 0.5" (F2 / seed-saved bulk) are not
#   distinguishable. Only individual-plant genotyping resolves that.
# ==============================================================================

assign_sample_state <- function(row, rules) {

  sep_clear   <- rules$separation_clear     %||% 0.30
  mq_clear    <- rules$match_quality_clear  %||% 0.60
  div_tol     <- rules$diversity_tolerance  %||% 0.02
  share_lo    <- rules$share_minor_low      %||% 0.10
  share_hi    <- rules$share_minor_high     %||% 0.35
  share_bal   <- rules$share_balanced       %||% 0.35
  het_lo      <- rules$share_het_low        %||% 0.40
  het_hi      <- rules$share_het_high       %||% 0.60
  offaxis_hi  <- rules$offaxis_high         %||% 0.50
  disp_hi     <- rules$dispersion_high      %||% 0.12

  reasons <- character(0)

  # --- 1. Technical quality ---------------------------------------------
  if (!is.na(row$QC_Flag) && row$QC_Flag != "OK") {
    return(list(state = "Poor quality / uninformative",
                basis = paste0("QC_Flag=", row$QC_Flag)))
  }

  # --- 2. Can the panel even resolve this call? -------------------------
  if (!is.na(row$Reference_Quality_Class) &&
      row$Reference_Quality_Class == "Unresolvable" &&
      !is.na(row$Match_Quality) && row$Match_Quality >= mq_clear) {
    return(list(state = "Reference-ambiguous",
                basis = paste0("bin unresolvable, Ref_Distinctiveness=",
                               round(row$Ref_Distinctiveness %||% NA, 2))))
  }

  div_elevated <- !is.na(row$Diversity_Excess) && row$Diversity_Excess >  div_tol
  div_normal   <- !is.na(row$Diversity_Excess) && row$Diversity_Excess <= div_tol

  share   <- row$Second_Component_Share
  offaxis <- row$Offaxis_Ratio
  disp    <- row$AF_Dispersion

  all_failed <- !is.na(row$Tier) && row$Tier == "Tier 3"

  # --- 3. Uniform heterozygous material --------------------------------
  # Midway between two bins, the two-component model fits well, diversity is
  # elevated, and the per-locus fractions are TIGHT around the fit.
  if (!is.na(share) && share >= het_lo && share <= het_hi &&
      (is.na(offaxis) || offaxis < offaxis_hi) &&
      div_elevated &&
      !is.na(disp) && disp < disp_hi) {
    return(list(state = "Uniform het material (F1 / hybrid-like)",
                basis = paste0("share=", round(share, 2),
                               ", dispersion=", round(disp, 3), " (tight)",
                               ", diversity excess=", round(row$Diversity_Excess, 3))))
  }

  # --- 4. Balanced mixture ---------------------------------------------
  if (!is.na(share) && share >= share_bal && div_elevated &&
      (is.na(disp) || disp >= disp_hi)) {
    return(list(state = "Balanced mixture",
                basis = paste0("share=", round(share, 2),
                               ", diversity excess=", round(row$Diversity_Excess, 3),
                               ifelse(is.na(disp), ", dispersion unavailable",
                                      paste0(", dispersion=", round(disp, 3), " (wide)")))))
  }

  # --- 5. Predominant variety plus a minor component -------------------
  if (!is.na(share) && share >= share_lo && share < share_hi && div_elevated) {
    return(list(state = "Predominant + minor admixture",
                basis = paste0("share=", round(share, 2),
                               ", diversity excess=", round(row$Diversity_Excess, 3))))
  }

  # --- 6. Likely novel -------------------------------------------------
  # Consistent identity, every pipeline beyond threshold, does NOT sit between
  # two references, and no excess diversity.
  if (all_failed && (is.na(offaxis) || offaxis >= offaxis_hi) && !div_elevated) {
    return(list(state = "Likely novel",
                basis = paste0("all pipelines fail; off-axis=",
                               ifelse(is.na(offaxis), "NA", round(offaxis, 2)))))
  }

  # --- 7. Related but distinct -----------------------------------------
  if (all_failed && !div_elevated) {
    return(list(state = "Related but distinct (seed-saved / selection)",
                basis = paste0("fails threshold but separation=",
                               ifelse(is.na(row$Separation), "NA", round(row$Separation, 2)))))
  }

  # --- 8. True-to-type -------------------------------------------------
  if (!is.na(row$Category) && row$Category == "Clear Match" &&
      (is.na(row$Separation) || row$Separation >= sep_clear) &&
      !div_elevated) {
    return(list(state = "True-to-type",
                basis = paste0("unanimous pass, separation=",
                               ifelse(is.na(row$Separation), "NA", round(row$Separation, 2)))))
  }

  list(state = "Indeterminate",
       basis = "evidence does not match a single state cleanly")
}


# --- Confidence, and why a call was held back -------------------------------
assign_confidence <- function(report, rules) {

  mq_clear <- rules$match_quality_clear %||% 0.60

  reasons <- rep("", nrow(report))

  add <- function(vec, cond, text) {
    ifelse(cond & nzchar(vec), paste(vec, text, sep = "; "),
           ifelse(cond, text, vec))
  }

  reasons <- add(reasons, !is.na(report$QC_Flag) & report$QC_Flag != "OK",
                 paste0("technical QC: ", report$QC_Flag))
  reasons <- add(reasons, !is.na(report$Reference_Quality_Class) &
                          report$Reference_Quality_Class == "Unresolvable",
                 "assigned bin is not resolvable from its nearest neighbour")
  reasons <- add(reasons, !is.na(report$Reference_Quality_Class) &
                          report$Reference_Quality_Class == "Marginal",
                 "assigned bin is only marginally resolvable")
  reasons <- add(reasons, !is.na(report$N_Pipelines_Contributing) &
                          report$N_Pipelines_Contributing < 2,
                 "fewer than two pipelines contributed")

  low <- (!is.na(report$QC_Flag) & report$QC_Flag != "OK") |
         (!is.na(report$Reference_Quality_Class) &
            report$Reference_Quality_Class == "Unresolvable") |
         (!is.na(report$N_Pipelines_Contributing) & report$N_Pipelines_Contributing < 2) |
         (!is.na(report$Match_Quality) & report$Match_Quality < 0.3)

  high <- !low &
          !is.na(report$Category) & report$Category == "Clear Match" &
          !is.na(report$Match_Quality) & report$Match_Quality >= mq_clear &
          !is.na(report$Reference_Quality_Class) &
            report$Reference_Quality_Class == "Resolvable"

  report$Confidence <- ifelse(low, "Low", ifelse(high, "High", "Moderate"))
  report$Downgrade_Reason <- reasons
  report
}


# ==============================================================================
# SECTION 6: MIXTURE EVIDENCE FROM ALLELE FRACTIONS (count data only)
# ==============================================================================
# The distance geometry gives an indication of the second component's share for
# every metric. Where genuine dosage information exists, this fits the model
# directly and, crucially, measures the DISPERSION of the observed fractions
# around the fit - the one statistic that separates uniform heterozygous
# material from a physical mixture.
#
# For numeric 0/1/2 input the per-sample allele fraction is quantised to
# {0, 0.5, 1}, so the dosage signal a mixture lives in has already been
# discarded upstream. The share is still reported, flagged "coarse", and the
# dispersion is left NA rather than fabricated.
# ==============================================================================

compute_mixture_evidence <- function(report, counts_path, references_meta,
                                     data_format, cfg) {

  blank <- report %>%
    mutate(
      Mixture_Fit_Share        = NA_real_,
      Mixture_Fit_RMSE         = NA_real_,
      AF_Dispersion            = NA_real_,
      Mixture_Fit_Loci         = NA_integer_,
      Mixture_Evidence_Quality = if (is_count_data(data_format)) "unavailable" else "coarse (numeric input)"
    )

  if (!file.exists(counts_path)) return(blank)

  cat("\n--- Computing two-component mixture evidence ---\n")

  counts <- read_csv_ids_as_character(counts_path, check.names = FALSE)
  snps   <- unique(counts$MarkerName)

  ref_counts <- as.matrix(counts[seq(1, nrow(counts), 2), -1])
  alt_counts <- as.matrix(counts[seq(2, nrow(counts), 2), -1])
  rownames(ref_counts) <- snps
  rownames(alt_counts) <- snps

  p_mat <- allele_fraction_matrix(
    ref_counts, alt_counts,
    min_depth = (cfg$mixture_min_depth %||% 2),
    shrink    = TRUE
  )

  # Mean allele-fraction profile of each reference bin.
  bin_of <- setNames(references_meta$representative_label,
                     as.character(references_meta$short_name))

  ref_cols <- intersect(colnames(p_mat), names(bin_of))
  if (length(ref_cols) == 0) return(blank)

  bins   <- split(ref_cols, bin_of[ref_cols])
  prof   <- vapply(bins, function(cols) rowMeans(p_mat[, cols, drop = FALSE], na.rm = TRUE),
                   FUN.VALUE = numeric(nrow(p_mat)))

  min_diff <- cfg$mixture_min_locus_diff %||% 0.5
  min_loci <- cfg$mixture_min_loci       %||% 30

  out <- blank

  # Group by (bin1, bin2) so the informative locus mask is derived once per pair.
  pair_key <- paste(report$Consensus_Label, report$Second_Component_Label, sep = "||")
  groups   <- split(seq_len(nrow(report)), pair_key)

  n_done <- 0

  for (key in names(groups)) {

    parts <- strsplit(key, "||", fixed = TRUE)[[1]]
    if (length(parts) != 2) next

    b1 <- parts[1]; b2 <- parts[2]
    if (is.na(b1) || is.na(b2) || !(b1 %in% colnames(prof)) || !(b2 %in% colnames(prof))) next

    idx <- groups[[key]]

    for (i in idx) {
      samp <- report$Farmer_Sample_ID[i]
      if (!(samp %in% colnames(p_mat))) next

      fit <- fit_two_component_mixture(
        p_sample = p_mat[, samp],
        p_ref1   = prof[, b1],
        p_ref2   = prof[, b2],
        min_diff = min_diff,
        min_loci = min_loci
      )

      out$Mixture_Fit_Share[i] <- round(fit$share, 3)
      out$Mixture_Fit_RMSE[i]  <- round(fit$rmse, 4)
      out$Mixture_Fit_Loci[i]  <- fit$n_loci

      # Dispersion is only meaningful with real dosage information.
      if (is_count_data(data_format)) {
        out$AF_Dispersion[i]            <- round(fit$dispersion, 4)
        out$Mixture_Evidence_Quality[i] <- if (is.na(fit$share)) "too few informative loci" else "quantitative"
      } else {
        out$Mixture_Evidence_Quality[i] <- "coarse (numeric input)"
      }

      n_done <- n_done + 1
    }
  }

  cat(paste0("  - Fitted ", n_done, " samples against their top two bins.\n"))
  out
}


# ==============================================================================
# SECTION 7: DIAGNOSTIC DENDROGRAMS
# ==============================================================================

generate_diagnostic_dendrogram <- function(sample_ids, raw_counts, master_table,
                                           metadata_df, lookup_df, output_file,
                                           pipelines, config) {

  cat(paste("  - Generating dendrogram for", length(sample_ids), "samples...\n"))

  # filtered_raw_counts.csv has a SINGLE leading index column (MarkerName), so
  # only the first column is dropped when enumerating the sample columns.
  # Dropping two columns here would silently discard the first reference sample.
  all_cols <- colnames(raw_counts)[-1]
  target_cols <- as.character(sample_ids)
  target_cols <- target_cols[target_cols %in% colnames(raw_counts)]

  if (length(target_cols) == 0) return()

  ref_cols <- as.character(metadata_df$short_name[metadata_df$reference != "None"])
  ref_cols <- ref_cols[ref_cols %in% all_cols]
  cols_to_keep <- c(ref_cols, target_cols)

  # Distance via the shared Nei implementation, so the dendrogram is on exactly
  # the same scale as the scores that produced the tiers.
  ref_sub <- raw_counts[seq(1, nrow(raw_counts), 2), cols_to_keep]
  alt_sub <- raw_counts[seq(2, nrow(raw_counts), 2), cols_to_keep]

  nei_dist <- calc_nei_distance(
    ref_sub, alt_sub,
    min_overlap_frac = (config$distance %||% list())$min_pair_overlap %||% 0.3,
    verbose = FALSE
  )

  hc <- hclust(as_hclust_safe_dist(nei_dist, "dendrogram Nei matrix"),
               method = "complete")
  dend <- as.dendrogram(hc)
  labels_df <- data.frame(label = labels(dend))

  ref_meta_lookup <- metadata_df %>%
    filter(reference != "None") %>%
    select(short_name, reference) %>%
    distinct() %>%
    left_join(lookup_df, by = c("reference" = "reference_variety")) %>%
    mutate(
      mapped_reference = ifelse(
        !is.na(representative_label) & representative_label != "",
        representative_label,
        reference
      )
    )

  unique_varieties <- sort(unique(ref_meta_lookup$mapped_reference))
  n_varieties <- length(unique_varieties)

  if (n_varieties < 8) {
    palette <- RColorBrewer::brewer.pal(max(n_varieties, 3), "Dark2")
  } else {
    palette <- colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(n_varieties)
  }
  palette <- palette[seq_len(n_varieties)]
  names(palette) <- unique_varieties

  final_labels <- c()
  final_colors <- c()

  for (lbl in labels_df$label) {
    if (lbl %in% target_cols) {
      row <- master_table[master_table$Farmer_Sample_ID == lbl, ]

      # Categories where all contributing pipelines agree on the variety get a
      # clean "sample -> label" tag. This set MUST stay in sync with
      # calculate_tier(): the "(Provisional)" suffix was renamed to "(Weak)",
      # and if this list were not updated with it, every agreed-but-weak sample
      # would silently fall through to the conflict-string branch below.
      if (nrow(row) == 1 &&
          row$Category %in% c("Clear Match", "Clear Match (Weak)", "Likely Novel")) {
        final_labels <- c(final_labels, paste0(lbl, " -> ", row$Consensus_Label))
      } else {
        pl_labels <- c()
        if (nrow(row) == 1) {
          for (p in pipelines) {
            col_name <- paste0("Label_", p)
            if (col_name %in% names(row)) {
              assigned <- row[[col_name]]
              if (!is.na(assigned)) {
                p_short <- ifelse(p == "Allele_Fraction", "AF", p)
                p_short <- gsub("_HH", "", p_short)
                pl_labels <- rbind(pl_labels, data.frame(Pipe = p_short, Var = assigned))
              }
            }
          }
        }
        if (!is.null(pl_labels)) {
          grouped <- pl_labels %>%
            group_by(Var) %>%
            summarise(Pipes = paste(Pipe, collapse = "/"), .groups = "drop") %>%
            mutate(Str = paste(Pipes, "-", Var))
          conflict_str <- paste(grouped$Str, collapse = " vs ")
        } else {
          conflict_str <- "Unknown"
        }
        final_labels <- c(final_labels, paste0(lbl, ": ", conflict_str))
      }
      final_colors <- c(final_colors, "black")

    } else {
      meta_row <- ref_meta_lookup %>% filter(short_name == lbl)
      if (nrow(meta_row) > 0) {
        var_name <- as.character(meta_row$mapped_reference[1])
        final_labels <- c(final_labels, var_name)
        if (var_name %in% names(palette)) {
          final_colors <- c(final_colors, palette[[var_name]])
        } else {
          final_colors <- c(final_colors, "grey")
        }
      } else {
        final_labels <- c(final_labels, lbl)
        final_colors <- c(final_colors, "grey")
      }
    }
  }

  labels(dend) <- final_labels
  dend <- assign_values_to_leaves_nodePar(dend, 0.7, "lab.cex")
  dend <- set(dend, "labels_col", final_colors)

  pdf_height <- max(15, length(cols_to_keep) * 0.10)
  pdf(output_file, width = 20, height = pdf_height)
  par(mar = c(5, 4, 4, 25))
  plot(dend, horiz = TRUE, main = paste("Diagnostic Dendrogram"))
  legend(
    "topleft", legend = names(palette), fill = palette,
    title = "Reference Varieties", cex = 0.8, bty = "n", ncol = 2
  )
  dev.off()
}


# ==============================================================================
# SECTION 8: MAIN EXECUTION WRAPPER
# ==============================================================================

run_classification <- function(config) {

  cat("========================================================\n")
  cat("--- STEP 4: CLASSIFICATION & SYNTHESIS ---\n")
  cat("========================================================\n")

  # 1. Setup Directories
  input_dir_scores <- file.path(config$output_dir, "03_Score_Calculation_Output")
  input_dir_thresh <- file.path(config$output_dir, "02_Threshold_Validation_Output")
  input_dir_counts <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  output_dir       <- file.path(config$output_dir, "04_Classification_Output")

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  install_and_load_classification_packages()

  pipeline_conf <- readRDS(file.path(input_dir_counts, "pipeline_config.rds"))
  data_format   <- pipeline_conf$data_format %||% config$data_format

  rules <- config$state_rules %||% list()

  # 2. Dynamic Pipeline Detection
  avail_files <- Sys.glob(file.path(input_dir_scores, "Raw_Scores_*.csv"))
  detect_pipes <- sub("^Raw_Scores_(.*)\\.csv$", "\\1", basename(avail_files))

  if (!is.null(config$pipelines)) {
    PIPELINES_TO_USE <- intersect(detect_pipes, config$pipelines)
  } else {
    PIPELINES_TO_USE <- detect_pipes
  }
  cat(paste("Pipelines to use:", paste(PIPELINES_TO_USE, collapse = ", "), "\n"))
  if (length(PIPELINES_TO_USE) == 0) stop("No pipelines available to classify.")

  # 3. Load Data & Dictionaries
  cat("\n--- Loading Data & Dictionaries ---\n")

  metadata_df <- read_csv_ids_as_character(config$metadata_file)
  if (!is.null(config$ref_names_with_reps) &&
      config$ref_names_with_reps %in% colnames(metadata_df)) {
    metadata_df$reference <- metadata_df[[config$ref_names_with_reps]]
  }

  lookup_df <- read_optional_csv(
    file.path(input_dir_counts, "Reference_Set_Lookup_Table.csv"), "Synonym Dictionary")
  if (is.null(lookup_df)) {
    lookup_df <- data.frame(reference_variety = character(), representative_label = character())
  }

  signatures_df <- read_optional_csv(
    file.path(input_dir_counts, "Reference_Signatures.csv"), "Reference Signatures")

  diversity_ref <- read_optional_csv(
    file.path(input_dir_counts, "Reference_Diversity_Summary.csv"), "Reference Diversity Summary")

  constants_df <- read_optional_csv(
    file.path(input_dir_thresh, "Metric_Scale_Constants.csv"), "Metric Scale Constants")

  suggestions_df <- read_optional_csv(
    file.path(input_dir_thresh, "Threshold_Suggestions.csv"), "Threshold Suggestions")

  sample_stats <- read_optional_csv(
    file.path(input_dir_scores, "Sample_Heterozygosity.csv"), "Diversity and QC metrics")
  if (is.null(sample_stats)) {
    sample_stats <- data.frame(Sample_ID = character())
  }

  # Reference sample -> bin, needed for the mixture profiles.
  references_meta <- metadata_df %>%
    filter(reference != "None") %>%
    select(short_name, reference_variety = reference) %>%
    left_join(lookup_df, by = "reference_variety") %>%
    mutate(representative_label = coalesce(representative_label, reference_variety))

  synonym_dict <- lookup_df %>%
    group_by(representative_label) %>%
    summarise(Synonyms = paste(sort(unique(reference_variety)), collapse = " | "), .groups = "drop")

  # 4. Per-pipeline scoring at bin level
  cat("\n--- Applying Thresholds and Scoring at Bin Level ---\n")

  per_pipeline <- list()
  onenn_list   <- list()

  for (p in PIPELINES_TO_USE) {

    thresh_spec <- resolve_threshold(p, config, suggestions_df, signatures_df)

    cat(paste0("  - ", p, " | threshold mode: ", thresh_spec$mode,
               " | value: ", round(thresh_spec$value, 5),
               ifelse(identical(thresh_spec$mode, "per_variety"),
                      paste0(" (per-bin, ", length(thresh_spec$per_label), " bins)"), ""),
               "\n"))

    bin_file <- file.path(input_dir_scores, paste0("Variety_Level_Scores_", p, ".csv"))

    if (file.exists(bin_file)) {
      bin_scores   <- read_csv_ids_as_character(bin_file)
      label_matrix <- read_optional_matrix(
        file.path(input_dir_counts, paste0("Reference_Label_Matrix_", p, ".csv")))

      if (is.null(label_matrix)) {
        cat("      (no reference label matrix for this pipeline: separation and\n")
        cat("       mixture-share columns will be NA, everything else is unaffected)\n")
      }

      scored <- score_pipeline_at_bin_level(
        p, bin_scores, label_matrix, thresh_spec,
        if (!is.null(constants_df)) constants_df[constants_df$Pipeline == p, ] else NULL
      )

    } else {
      # Fallback for an output directory produced before bin-level scores
      # existed: use the 1-NN label as the bin and leave geometry NA.
      cat("      (Variety_Level_Scores not found; falling back to 1-NN scores)\n")
      raw <- read_csv_ids_as_character(file.path(input_dir_scores, paste0("Raw_Scores_", p, ".csv")))
      scored <- data.frame(
        Farmer_Sample_ID = raw$Farmer_Sample_ID,
        Bin_Best         = raw$Assigned_Representative_Label,
        d1               = raw$Best_Match_Score,
        Bin_Second       = NA_character_,
        d2               = NA_real_,
        D_between        = NA_real_,
        Separation       = NA_real_,
        Second_Share     = NA_real_,
        Offaxis          = NA_real_,
        Robustness_Ratio = NA_real_,
        Match_Quality    = NA_real_,
        Threshold_Used   = thresh_spec$value,
        Threshold_Source = thresh_spec$mode,
        Pipeline         = p,
        stringsAsFactors = FALSE
      )
      scored$Pass_Bool <- !is.na(scored$d1) & scored$d1 <= scored$Threshold_Used
    }

    if (is.null(scored)) next

    scored$Robustness_Flag <- ifelse(
      !is.na(scored$Robustness_Ratio) &
        scored$Robustness_Ratio < (config$robustness_threshold %||% 1.2),
      "Closely Related", "Distinct"
    )

    per_pipeline[[p]] <- scored

    # The 1-NN view is retained verbatim so nothing that depended on it breaks.
    raw <- read_csv_ids_as_character(file.path(input_dir_scores, paste0("Raw_Scores_", p, ".csv")))
    onenn_list[[p]] <- raw %>%
      select(Farmer_Sample_ID,
             OneNN_Label   = Assigned_Representative_Label,
             OneNN_Score   = Best_Match_Score,
             OneNN_Variety = Best_Match_Variety) %>%
      mutate(Pipeline = p)
  }

  if (length(per_pipeline) == 0) stop("No pipeline produced scores.")

  master_long <- bind_rows(per_pipeline)
  onenn_long  <- bind_rows(onenn_list)

  active <- names(per_pipeline)

  # 5. Assemble one row per farmer sample
  cat("\n--- Calculating Consensus ---\n")

  samples <- sort(unique(master_long$Farmer_Sample_ID))
  report  <- data.frame(Farmer_Sample_ID = samples, stringsAsFactors = FALSE)

  # Columns are written by explicit name, one pipeline at a time. The previous
  # version derived the label and pass vectors from two independently pivoted
  # frames and matched them by position, so their alignment depended on pivot
  # column order rather than on the pipeline name.
  for (p in active) {

    sp <- per_pipeline[[p]]
    idx <- match(report$Farmer_Sample_ID, sp$Farmer_Sample_ID)

    report[[paste0("Label_", p)]]        <- sp$Bin_Best[idx]
    report[[paste0("Score_", p)]]        <- sp$d1[idx]
    report[[paste0("Pass_", p)]]         <- sp$Pass_Bool[idx]
    report[[paste0("Threshold_", p)]]    <- sp$Threshold_Used[idx]
    report[[paste0("ThresholdSrc_", p)]] <- sp$Threshold_Source[idx]
    report[[paste0("Next_", p)]]         <- sp$Bin_Second[idx]
    report[[paste0("NextScore_", p)]]    <- sp$d2[idx]
    report[[paste0("Ratio_", p)]]        <- sp$Robustness_Ratio[idx]
    report[[paste0("Robust_", p)]]       <- sp$Robustness_Flag[idx]
    report[[paste0("MatchQuality_", p)]] <- sp$Match_Quality[idx]
    report[[paste0("Separation_", p)]]   <- sp$Separation[idx]
    report[[paste0("SecondShare_", p)]]  <- sp$Second_Share[idx]
    report[[paste0("Offaxis_", p)]]      <- sp$Offaxis[idx]

    on <- onenn_long[onenn_long$Pipeline == p, ]
    j  <- match(report$Farmer_Sample_ID, on$Farmer_Sample_ID)
    report[[paste0("OneNNLabel_", p)]]   <- on$OneNN_Label[j]
    report[[paste0("OneNNScore_", p)]]   <- on$OneNN_Score[j]
    report[[paste0("BestVariety_", p)]]  <- on$OneNN_Variety[j]
  }

  label_cols <- paste0("Label_", active)
  pass_cols  <- paste0("Pass_",  active)

  label_mat <- as.matrix(report[, label_cols, drop = FALSE])
  pass_mat  <- as.matrix(report[, pass_cols,  drop = FALSE])

  tier_list <- lapply(seq_len(nrow(report)), function(i) {
    calculate_tier(as.logical(pass_mat[i, ]), as.character(label_mat[i, ]))
  })

  report$Consensus_Label          <- vapply(tier_list, function(x) x$Consensus_Label, character(1))
  report$Tier                     <- vapply(tier_list, function(x) x$Tier, character(1))
  report$Category                 <- vapply(tier_list, function(x) x$Category, character(1))
  report$N_Pipelines_Contributing <- vapply(tier_list, function(x) as.integer(x$N_Pipelines_Contributing), integer(1))
  report$N_Pipelines_Agreeing     <- vapply(tier_list, function(x) as.integer(x$N_Pipelines_Agreeing), integer(1))

  # --- Consensus-level metric summaries --------------------------------
  # Restricted to the pipelines that chose the consensus bin. See Section 3b for
  # why, and for what happens when there is no consensus bin at all.
  geom <- summarise_consensus_geometry(report, active, report$Consensus_Label)

  report$Match_Quality          <- geom$Match_Quality
  report$Separation             <- geom$Separation
  report$Second_Component_Label <- geom$Second_Component_Label
  report$Second_Component_Share <- geom$Second_Component_Share
  report$Offaxis_Ratio          <- geom$Offaxis_Ratio

  cat(paste0("  - Consensus geometry from agreeing pipelines only",
             " (", sum(!is.na(geom$Separation)), " of ", nrow(report),
             " samples have a consensus bin to measure against).\n"))

  # 6. Diversity, its excess, reference quality and QC
  cat("\n--- Merging Diversity, Reference Quality and QC ---\n")

  keep_stats <- intersect(
    c("Sample_ID", "Adjusted_Ho", "N_Diversity_Loci",
      "Heterozygosity_Ho", "Valid_Loci_Count",
      "Call_Rate", "Mean_Depth", "N_Loci_Used", "QC_Flag"),
    colnames(sample_stats)
  )

  report <- report %>%
    left_join(sample_stats[, keep_stats, drop = FALSE],
              by = c("Farmer_Sample_ID" = "Sample_ID"))

  if (!("QC_Flag" %in% colnames(report))) report$QC_Flag <- NA_character_

  # Absolute diversity is close to uninterpretable across maize material types.
  # The excess over the ASSIGNED bin's own reference distribution is what
  # carries the signal, and it self-calibrates across crops.
  if (!is.null(diversity_ref)) {
    report <- report %>%
      left_join(
        diversity_ref %>%
          select(representative_label, Expected_Diversity_Ref,
                 Diversity_IQR_Ref, Diversity_Min_Ref, Diversity_Max_Ref),
        by = c("Consensus_Label" = "representative_label")
      ) %>%
      mutate(
        Diversity_Excess = round(Adjusted_Ho - Expected_Diversity_Ref, 4),
        Diversity_Vs_Ref_Range = case_when(
          is.na(Adjusted_Ho) | is.na(Diversity_Min_Ref) ~ NA_character_,
          Adjusted_Ho > Diversity_Max_Ref ~ "above reference range",
          Adjusted_Ho < Diversity_Min_Ref ~ "below reference range",
          TRUE ~ "within reference range"
        )
      )
  } else {
    report$Expected_Diversity_Ref   <- NA_real_
    report$Diversity_IQR_Ref        <- NA_real_
    report$Diversity_Excess         <- NA_real_
    report$Diversity_Vs_Ref_Range   <- NA_character_
  }

  # Reference panel quality for the assigned bin.
  if (!is.null(signatures_df) && "Reference_Quality_Class" %in% colnames(signatures_df)) {

    primary_metric <- if ("Nei" %in% active) "Nei" else active[1]

    ref_quality <- signatures_df %>%
      filter(Pipeline == primary_metric) %>%
      group_by(representative_label) %>%
      summarise(
        Ref_Within_Spread          = suppressWarnings(median(base_spread, na.rm = TRUE)),
        Ref_Nearest_Neighbour_Dist = suppressWarnings(median(min_dist_to_nearest_group, na.rm = TRUE)),
        Ref_Distinctiveness        = suppressWarnings(median(Ref_Distinctiveness, na.rm = TRUE)),
        Reference_Quality_Class    = dplyr::first(Reference_Quality_Class),
        Consensus_Bin_Size         = suppressWarnings(max(Consensus_Bin_Size, na.rm = TRUE)),
        Threshold_Basis_Source     = dplyr::first(UCL_source),
        .groups = "drop"
      )

    report <- report %>%
      left_join(ref_quality, by = c("Consensus_Label" = "representative_label"))
  } else {
    report$Ref_Within_Spread          <- NA_real_
    report$Ref_Nearest_Neighbour_Dist <- NA_real_
    report$Ref_Distinctiveness        <- NA_real_
    report$Reference_Quality_Class    <- NA_character_
    report$Consensus_Bin_Size         <- NA_integer_
    report$Threshold_Basis_Source     <- NA_character_
  }

  # Synonyms for the consensus and for each pipeline's own call.
  report <- report %>%
    left_join(synonym_dict, by = c("Consensus_Label" = "representative_label")) %>%
    rename(Consensus_Synonyms = Synonyms)

  for (p in active) {
    lbl_col <- paste0("Label_", p)
    syn_col <- paste0("Synonyms_", p)
    report <- report %>%
      left_join(synonym_dict, by = setNames("representative_label", lbl_col)) %>%
      rename(!!sym(syn_col) := Synonyms)
  }

  # 7. Mixture evidence
  report <- compute_mixture_evidence(
    report,
    file.path(input_dir_counts, "filtered_raw_counts.csv"),
    references_meta,
    data_format,
    config$mixture %||% list()
  )

  # 8. Sample state and confidence
  cat("\n--- Assigning Sample States ---\n")

  states <- lapply(seq_len(nrow(report)), function(i) assign_sample_state(report[i, ], rules))
  report$Sample_State <- vapply(states, function(x) x$state, character(1))
  report$State_Basis  <- vapply(states, function(x) x$basis, character(1))

  report <- assign_confidence(report, rules)

  print(table(report$Sample_State))

  final_report <- report %>% arrange(Tier, Category, desc(Confidence))

  write.csv(final_report, file.path(output_dir, "Final_Comprehensive_Report.csv"), row.names = FALSE)
  cat("\n  - Final_Comprehensive_Report.csv saved.\n")

  # 9. Visualizations
  cat("\n--- Generating Visualizations ---\n")

  # A. Pipeline Health
  pipeline_stats_list <- list()
  for (p in active) {
    col_pass   <- paste0("Pass_", p)
    col_robust <- paste0("Robust_", p)
    col_label  <- paste0("Label_", p)

    if (all(c(col_pass, col_robust, col_label) %in% names(final_report))) {
      total_n <- nrow(final_report)
      n_pass  <- sum(final_report[[col_pass]] == TRUE, na.rm = TRUE)

      pass_indices <- which(final_report[[col_pass]] == TRUE)
      n_robust <- sum(final_report[[col_robust]][pass_indices] == "Distinct", na.rm = TRUE)
      matches_con <- sum(final_report[[col_label]] == final_report$Consensus_Label, na.rm = TRUE)

      pipeline_stats_list[[p]] <- data.frame(
        Pipeline = p, Total = total_n, Pass_Rate = round((n_pass / total_n) * 100, 1),
        Robust_in_Pass = round(ifelse(n_pass > 0, (n_robust / n_pass) * 100, 0), 1),
        Agreement = round((matches_con / total_n) * 100, 1),
        Median_Match_Quality = round(median(final_report[[paste0("MatchQuality_", p)]], na.rm = TRUE), 3),
        Median_Separation    = round(median(final_report[[paste0("Separation_", p)]], na.rm = TRUE), 3)
      )
    }
  }
  write.csv(bind_rows(pipeline_stats_list),
            file.path(output_dir, "Summary_Pipeline_Metrics.csv"), row.names = FALSE)

  # B. Quality Stack (styling unchanged)
  plot_data_list <- list()
  for (p in active) {
    col_pass   <- paste0("Pass_", p)
    col_robust <- paste0("Robust_", p)

    if (all(c(col_pass, col_robust) %in% names(final_report))) {
      status <- ifelse(
        final_report[[col_pass]] == FALSE, "Fail",
        ifelse(final_report[[col_robust]] == "Distinct", "Pass (Distinct)", "Pass (Closely Related)")
      )
      plot_data_list[[p]] <- data.frame(Pipeline = p, Status = status)
    }
  }

  status_colors <- c("Fail" = "#D55E00", "Pass (Closely Related)" = "#F0E442",
                     "Pass (Distinct)" = "#009E73")

  p_stack <- ggplot(bind_rows(plot_data_list), aes(x = Pipeline, fill = Status)) +
    geom_bar(position = "fill") +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = status_colors) +
    theme_bw() +
    labs(title = "Pipeline Quality Stack")

  ggsave(file.path(output_dir, "Plot_Pipeline_Assignment_Metrics.png"), p_stack, width = 8, height = 6)

  # C. Consensus Tiers (styling unchanged, with a ramp guard for >9 categories)
  n_cat <- length(unique(final_report$Category))
  cat_fill <- if (n_cat <= 9) {
    scale_fill_brewer(palette = "Set1")
  } else {
    scale_fill_manual(values = colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(n_cat))
  }

  p_tiers <- ggplot(final_report, aes(x = Tier, fill = Category)) +
    geom_bar(position = "stack") +
    theme_bw() +
    labs(title = "Consensus Tiers & Sub-Categories", x = "Tier", y = "Count") +
    cat_fill +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

  ggsave(file.path(output_dir, "Plot_Consensus_Tiers.png"), p_tiers, width = 8, height = 6)

  # D. Sample states by confidence (new)
  n_state <- length(unique(final_report$Sample_State))
  state_fill <- if (n_state <= 8) {
    scale_fill_brewer(palette = "Dark2")
  } else {
    scale_fill_manual(values = colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(n_state))
  }

  p_states <- ggplot(final_report, aes(y = Sample_State, fill = Confidence)) +
    geom_bar() +
    scale_fill_manual(values = c("High" = "#009E73", "Moderate" = "#F0E442", "Low" = "#D55E00")) +
    theme_bw() +
    labs(title = "Interpreted sample states", y = "", x = "Count")

  ggsave(file.path(output_dir, "Plot_Sample_States.png"), p_states, width = 9, height = 6)

  # 10. Diagnostic Dendrograms
  cat("\n--- Generating Dendrograms ---\n")
  counts_file <- file.path(input_dir_counts, "filtered_raw_counts.csv")

  if (file.exists(counts_file)) {
    raw_counts <- read_csv_ids_as_character(counts_file, check.names = FALSE)

    for (tier_val in c("Tier 1", "Tier 2", "Tier 3", "Tier 4")) {
      target_samples <- final_report %>% filter(Tier == tier_val) %>% pull(Farmer_Sample_ID)
      if (length(target_samples) > 0) {
        file_name <- paste0("Dendrogram_", gsub(" ", "_", tier_val), ".pdf")
        generate_diagnostic_dendrogram(
          target_samples, raw_counts, final_report, metadata_df,
          lookup_df, file.path(output_dir, file_name), active, config
        )
      }
    }
  } else {
    cat("  - Skipping dendrograms (filtered_raw_counts.csv not found).\n")
  }

  cat("\n--- STEP 4 COMPLETE ---\n")
}


# ==============================================================================
# INTERACTIVE TESTING / DEBUGGING
# ==============================================================================
if (FALSE) {
  if (!require("yaml")) install.packages("yaml")
  config <- yaml::read_yaml("config.yml")
  source("R/00_distance_functions.R")
  run_classification(config)
}
