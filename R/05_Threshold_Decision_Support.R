# ==============================================================================
# STEP 3.5 (SUPPORT): THRESHOLD DECISION SUPPORT
# ==============================================================================
# Author: Bioinformatics Analyst
#
# WHAT THIS IS FOR
# ----------------
# Steps 1-2 derive candidate thresholds from the REFERENCE panel: how tight
# replicates of the same variety sit, and how far apart the bins are. Those
# candidates are honest but they answer a reference-panel question, and the
# panel is clean in a way farmer samples are not.
#
# This module answers the field question instead, using only outputs that
# already exist when the pipeline pauses after Step 3:
#
#   "How small does a distance have to be before it stops being the kind of
#    distance an UNRELATED sample-variety pair produces?"
#
# The trick is that Step 3 already computed the distance from every farmer
# sample to every reference bin (Variety_Level_Scores_*.csv). For any one
# sample, at most one of those bins is its variety; every other pair in that
# table is a mismatch. Pooling the mismatched distances gives an empirical
# null distribution that needs no labels, no truth set and no assumptions
# about how common each variety is.
#
# A threshold is then just a low quantile of that null. Setting it at the 2nd
# percentile means: "a distance this small turns up in 2% of unrelated pairs."
# That is a false-positive rate, stated up front, in the same units the user
# already has to think in. It is the same logic as a BLAST E-value or a
# mass-spectrometry decoy database.
#
# WHAT IT DOES NOT DO
# -------------------
# It does not write to config.yml and it does not pick a threshold for you.
# It writes a table and a plot, prints a paste-ready block, and stops. The
# number is entered by hand, which keeps the decision reviewable and keeps
# Step 4 reading a single source of truth (config.yml).
#
# INPUTS  (all Step 1-3 outputs, all already on disk at the pause)
#   03_Score_Calculation_Output/Variety_Level_Scores_<pipeline>.csv   required
#   01_Reference_Characterization_Output/Reference_Signatures.csv     optional
#   02_Threshold_Validation_Output/Threshold_Suggestions.csv          optional
#   config$metadata_file                                             optional
#
# OUTPUTS (written beside the Step 3 diagnostics, so the pause has one folder)
#   03_Score_Calculation_Output/Threshold_Decision_Table.csv
#   03_Score_Calculation_Output/Threshold_Decision_Per_Variety.csv
#   03_Score_Calculation_Output/Plot_Threshold_Decision.pdf
# ==============================================================================


# ==============================================================================
# SECTION 1: DEFAULTS
# ==============================================================================
# Everything here can be overridden from the 'threshold_support:' block in
# config.yml. The defaults are chosen so that an existing config still runs.

TDS_DEFAULTS <- list(

  # The one dial. 0.02 = "accept a distance that 2% of unrelated pairs reach".
  target_fpr = 0.02,

  # Other values shown in the table, so the cost of moving the dial is visible.
  fpr_grid = c(0.005, 0.01, 0.02, 0.03, 0.05),

  # Drop each bin's nearest neighbouring bin from the null. Those pairs
  # (BAZOOKA vs BAZOOKA IR) are not really unrelated, so leaving them in makes
  # the null pessimistic and the threshold tighter. FALSE is the conservative
  # choice and the default: the nearest neighbour supplies exactly the hardest
  # negatives a threshold exists to reject.
  exclude_nearest_neighbour = FALSE,

  # Also derive a threshold per bin and report the spread. This is a
  # DIAGNOSTIC, not a recommendation: config.yml takes one number per
  # pipeline, and a per-variety rule needs its own justification.
  per_variety_diagnostic = TRUE,

  # Always build the table, even when thresholds are already set. Off by
  # default so that the second pass goes straight to Step 4.
  always = FALSE,

  # --- optional label check ---------------------------------------------------
  # Sources whose purported variety is reliable enough to score against. Pick
  # these on provenance grounds BEFORE looking at any agreement rate, or the
  # check stops being independent. NULL skips it.
  trusted_sources = NULL,

  # Name pairs to score as "Similar" rather than "Different" (known synonyms
  # or near-identical releases).
  similar_families = NULL,

  # Consensus values that mean "no call".
  no_consensus = c("None", "Unassigned")
)


# ==============================================================================
# SECTION 2: SMALL HELPERS
# ==============================================================================

# Sample IDs are numeric-looking but are identifiers. Read them as character or
# leading zeros and large IDs silently change.
tds_read <- function(path) {
  read.csv(path, stringsAsFactors = FALSE,
           colClasses = c(Farmer_Sample_ID = "character"))
}

# Resolve one setting: config first, then the default.
tds_opt <- function(config, name) {
  user <- config$threshold_support[[name]]
  if (is.null(user)) TDS_DEFAULTS[[name]] else user
}

# Best match for each sample: argmin over bins. No threshold is consulted here,
# which is the whole reason the null is not circular - assignment happens
# before, and independently of, any cut-off.
tds_best_match <- function(scores) {
  o <- scores[order(scores$Farmer_Sample_ID, scores$Distance), ]
  o[!duplicated(o$Farmer_Sample_ID), ]
}

# Youden's J at one cut-point: sensitivity + specificity - 1.
tds_youden_j <- function(score, positive, cut) {
  if (!any(positive) || !any(!positive)) return(NA_real_)
  mean(score[positive]  <= cut, na.rm = TRUE) -
  mean(score[!positive] <= cut, na.rm = TRUE)
}

# "LONGE5 var b" -> "LONGE5". Variant suffixes are analyst annotations, not
# breeder names, so they must not count as a disagreement.
tds_strip_variant <- function(x) sub("[[:space:]]+var[[:space:]]+[a-z]$", "", x)

# Score the purported variety against the call: Same / Similar / Different.
tds_classify_purported <- function(purported, consensus, similar_families,
                                   no_consensus) {
  out <- rep(NA_character_, length(purported))

  for (i in seq_along(purported)) {
    p <- purported[i]
    k <- consensus[i]

    if (is.na(p) || is.na(k) || p == "" || k == "") next
    if (k %in% no_consensus) next

    base <- tds_strip_variant(k)

    out[i] <-
      if (identical(p, base)) {
        "Same"
      } else if (any(vapply(similar_families,
                            function(f) all(sort(c(p, base)) == sort(f)),
                            logical(1)))) {
        "Similar"
      } else {
        "Different"
      }
  }
  out
}

# Majority label across the pipelines' best matches. Step 4 owns the real
# consensus; this is a local reconstruction so that the per-bin diagnostics
# below have something to group by while Step 4 has not run yet. No majority
# means no group, which is exactly how Step 4 treats it too.
tds_consensus_label <- function(label_matrix, no_consensus) {

  apply(label_matrix, 1, function(labels) {
    labels <- labels[!is.na(labels)]
    if (length(labels) == 0) return(no_consensus[1])

    tab <- sort(table(labels), decreasing = TRUE)
    if (as.integer(tab[1]) > length(labels) / 2) names(tab)[1] else no_consensus[1]
  })
}


# ==============================================================================
# SECTION 3: THE EMPIRICAL NULL
# ==============================================================================

# Pooled null for one pipeline: the distance of every (sample, bin) pair where
# the bin is NOT the one the sample was assigned to.
#
# With 1,122 samples and 10 bins there are 11,220 pairs, of which 1,122 are
# best matches; the remaining ~10,098 are the null. It is large, it is free,
# and it does not depend on how common any variety happens to be in the survey.
tds_pooled_null <- function(scores, assignment, nearest_map = NULL,
                            exclude_nearest = FALSE) {

  d <- merge(scores, assignment, by = "Farmer_Sample_ID")
  d <- d[d$Representative_Label != d$assigned_label, ]

  # Optionally remove the assigned bin's nearest neighbour. Keep this FALSE to
  # stay conservative; see the note in SECTION 1.
  if (exclude_nearest && !is.null(nearest_map)) {
    nn <- nearest_map$nearest[match(d$assigned_label, nearest_map$label)]
    d  <- d[is.na(nn) | d$Representative_Label != nn, ]
  }

  d$Distance[is.finite(d$Distance)]
}

# Per-bin null: for bin v, the distances to v of every sample NOT assigned to v.
# Used for the per-variety diagnostic only.
tds_per_bin_nulls <- function(scores, assignment) {

  d <- merge(scores, assignment, by = "Farmer_Sample_ID")
  d <- d[d$Representative_Label != d$assigned_label, ]

  split(d$Distance, d$Representative_Label)
}

# A threshold is a low quantile of the null. That is the entire estimator.
tds_threshold_from_null <- function(null_values, target_fpr) {
  if (length(null_values) == 0) return(NA_real_)
  as.numeric(quantile(null_values, target_fpr, na.rm = TRUE))
}


# ==============================================================================
# SECTION 4: MAIN
# ==============================================================================

run_threshold_decision_support <- function(config) {

  # --- 4.1 settings -----------------------------------------------------------
  target_fpr      <- tds_opt(config, "target_fpr")
  fpr_grid        <- sort(unique(c(tds_opt(config, "fpr_grid"), target_fpr)))
  exclude_nearest <- isTRUE(tds_opt(config, "exclude_nearest_neighbour"))
  do_per_variety  <- isTRUE(tds_opt(config, "per_variety_diagnostic"))
  trusted_sources <- tds_opt(config, "trusted_sources")
  no_consensus    <- tds_opt(config, "no_consensus")

  # similar_families arrives from YAML as a list of 2-element lists.
  similar_families <- tds_opt(config, "similar_families")
  if (is.null(similar_families)) similar_families <- list()
  similar_families <- lapply(similar_families, as.character)

  score_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")
  ref_dir   <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  val_dir   <- file.path(config$output_dir, "02_Threshold_Validation_Output")

  # --- 4.2 which pipelines actually have scores on disk -----------------------
  # Intersecting with the files present means a stale Variety_Level_Scores file
  # from a previous pipeline selection cannot sneak into the table.
  available <- sub("^Variety_Level_Scores_(.*)\\.csv$", "\\1",
                   basename(Sys.glob(file.path(score_dir,
                                               "Variety_Level_Scores_*.csv"))))
  pipelines <- intersect(config$pipelines, available)

  if (length(pipelines) == 0) {
    message(">>> [SKIP] Threshold decision support: no Variety_Level_Scores files yet.")
    return(invisible(NULL))
  }

  message("\n========================================================")
  message("THRESHOLD DECISION SUPPORT (empirical null)")
  message("========================================================")
  message("pipelines : ", paste(pipelines, collapse = ", "))
  message("target FPR: ", target_fpr,
          "  (a distance this small occurs in ",
          format(100 * target_fpr, trim = TRUE), "% of unrelated pairs)")

  # --- 4.3 load the score tables and derive assignments -----------------------
  scores      <- list()
  assignments <- list()
  best_dist   <- list()   # per pipeline: named vector, sample -> best distance
  best_label  <- list()   # per pipeline: named vector, sample -> best bin

  for (p in pipelines) {

    sc <- tds_read(file.path(score_dir, paste0("Variety_Level_Scores_", p, ".csv")))
    bm <- tds_best_match(sc)

    scores[[p]]      <- sc
    assignments[[p]] <- data.frame(Farmer_Sample_ID = bm$Farmer_Sample_ID,
                                   assigned_label   = bm$Representative_Label,
                                   stringsAsFactors = FALSE)
    best_dist[[p]]   <- setNames(bm$Distance, bm$Farmer_Sample_ID)
    best_label[[p]]  <- setNames(bm$Representative_Label, bm$Farmer_Sample_ID)
  }

  # One row per sample, in a stable order, so the pipelines line up.
  sample_ids <- sort(unique(unlist(lapply(assignments, `[[`, "Farmer_Sample_ID"))))

  label_matrix <- sapply(pipelines, function(p) best_label[[p]][sample_ids])
  label_matrix <- matrix(label_matrix, nrow = length(sample_ids),
                         dimnames = list(sample_ids, pipelines))

  dist_matrix  <- sapply(pipelines, function(p) as.numeric(best_dist[[p]][sample_ids]))
  dist_matrix  <- matrix(dist_matrix, nrow = length(sample_ids),
                         dimnames = list(sample_ids, pipelines))

  consensus <- tds_consensus_label(label_matrix, no_consensus)

  message("samples   : ", length(sample_ids))

  # --- 4.4 nearest-neighbour map, per pipeline --------------------------------
  # Reference_Signatures.csv is long by pipeline, so it MUST be filtered by
  # pipeline before de-duplicating - otherwise one pipeline's geometry gets
  # applied to another's distances, which are on a different scale.
  nearest_maps <- list()
  sig_path <- file.path(ref_dir, "Reference_Signatures.csv")

  if (file.exists(sig_path)) {
    sig <- read.csv(sig_path, stringsAsFactors = FALSE)
    for (p in pipelines) {
      s <- sig[sig$Pipeline == p, c("representative_label", "nearest_group_label")]
      if (nrow(s) == 0) next
      names(s) <- c("label", "nearest")
      nearest_maps[[p]] <- s[!duplicated(s$label), ]
    }
  }

  # --- 4.5 the pipeline's own Step 2 candidates, for comparison ---------------
  own <- NULL
  sugg_path <- file.path(val_dir, "Threshold_Suggestions.csv")
  if (file.exists(sugg_path)) own <- read.csv(sugg_path, stringsAsFactors = FALSE)

  # --- 4.6 optional label check ----------------------------------------------
  # An independent yardstick: samples from sources that ought to know what they
  # sold. Used to REPORT Youden's J per candidate, never to choose the value.
  check <- NULL

  if (!is.null(trusted_sources) && !is.null(config$metadata_file) &&
      file.exists(config$metadata_file)) {

    meta <- read.csv(config$metadata_file, stringsAsFactors = FALSE,
                     colClasses = c(short_name = "character"))

    mcols         <- config$metadata_columns
    purported_col <- if (is.null(mcols$purported_variety)) "purported_variety" else mcols$purported_variety
    source_col    <- if (is.null(mcols$source)) "source" else mcols$source

    missing_cols <- setdiff(c("short_name", source_col, purported_col), names(meta))
    if (length(missing_cols) > 0) {
      message("label check: metadata has no column ",
              paste0("'", missing_cols, "'", collapse = ", "),
              " (see metadata_columns in config.yml)")
    }

    if (length(missing_cols) == 0) {
      meta <- meta[!duplicated(meta$short_name), ]
      idx  <- match(sample_ids, meta$short_name)

      agreement <- tds_classify_purported(meta[[purported_col]][idx], consensus,
                                          similar_families, no_consensus)
      in_check  <- !is.na(idx) &
                   meta[[source_col]][idx] %in% trusted_sources &
                   !is.na(agreement)

      if (sum(in_check) >= 30) {
        check <- list(rows = which(in_check),
                      y    = agreement[in_check] %in% c("Same", "Similar"))
        message("label check: ", sum(in_check), " trusted-source samples (",
                sum(check$y), " concordant, ", sum(!check$y), " discordant)")
      }
    }
  }

  if (is.null(check)) {
    message("label check: unavailable - the verification columns will be blank")
  }

  # --- 4.7 score every candidate for every pipeline ---------------------------
  rows        <- list()
  per_variety <- list()
  recommended <- setNames(rep(NA_real_, length(pipelines)), pipelines)
  nulls       <- list()

  for (p in pipelines) {

    farmer_best <- dist_matrix[, p]

    null_p <- tds_pooled_null(scores[[p]], assignments[[p]],
                              nearest_maps[[p]], exclude_nearest)
    nulls[[p]] <- null_p

    # --- candidates: the FPR grid ---------------------------------------------
    cand <- data.frame(
      candidate = sprintf("null FPR %s%%", format(100 * fpr_grid, trim = TRUE)),
      threshold = vapply(fpr_grid,
                         function(a) tds_threshold_from_null(null_p, a),
                         numeric(1)),
      stringsAsFactors = FALSE)

    # --- candidates: what Step 2 suggested from the reference panel -----------
    if (!is.null(own) && p %in% own$Pipeline) {
      o <- own[own$Pipeline == p, ][1, ]
      cand <- rbind(cand, data.frame(
        candidate = c("step 2: median (ref)",
                      "step 2: permissive (ref)",
                      "step 2: best Youden (LOO)",
                      "step 2: 5% FNR (LOO)"),
        threshold = c(o$Typical_Threshold_Median,
                      o$Permissive_Threshold_Percentile,
                      o$Threshold_Best_Youden,
                      o$Threshold_at_5pct_FNR),
        stringsAsFactors = FALSE))
    }

    # --- candidate: whatever is currently sitting in config.yml ---------------
    # Only if it is a plain number. The keyword forms ("median", "calibrated")
    # are resolved inside Step 4, not here.
    current <- config$thresholds[[p]]
    if (!is.null(current) && is.numeric(current)) {
      cand <- rbind(cand, data.frame(candidate = "currently in config.yml",
                                     threshold = as.numeric(current),
                                     stringsAsFactors = FALSE))
    }

    # --- the per-bin fairness diagnostic --------------------------------------
    # If a threshold passes 90% of one variety and 20% of another, it is
    # selecting varieties rather than match quality. The SD of the per-bin pass
    # rate is the compact way to see that.
    bin_pass_sd <- function(cut) {
      by_bin <- split(farmer_best, consensus)
      by_bin <- by_bin[!names(by_bin) %in% no_consensus]
      by_bin <- by_bin[vapply(by_bin, length, integer(1)) >= 20]
      if (length(by_bin) < 2) return(NA_real_)
      sd(vapply(by_bin, function(v) 100 * mean(v <= cut, na.rm = TRUE), numeric(1)))
    }

    cand <- cand[!is.na(cand$threshold), ]

    for (i in seq_len(nrow(cand))) {

      t <- cand$threshold[i]

      rows[[length(rows) + 1]] <- data.frame(
        pipeline     = p,
        candidate    = cand$candidate[i],
        threshold    = round(t, 5),

        # what fraction of unrelated pairs this cut would admit
        null_fpr     = round(mean(null_p <= t, na.rm = TRUE), 4),

        # what fraction of farmer samples it would pass
        farmer_pass  = round(mean(farmer_best <= t, na.rm = TRUE), 3),

        # fairness across varieties (lower is more even)
        bin_pass_sd  = round(bin_pass_sd(t), 1),

        # the two label-check columns, blank when no trusted sources
        pc_retention = if (is.null(check)) NA_real_ else
                         round(mean(farmer_best[check$rows][check$y] <= t,
                                    na.rm = TRUE), 3),
        youden_J     = if (is.null(check)) NA_real_ else
                         round(tds_youden_j(farmer_best[check$rows],
                                            check$y, t), 3),
        stringsAsFactors = FALSE)
    }

    recommended[p] <- tds_threshold_from_null(null_p, target_fpr)

    # --- per-variety diagnostic ----------------------------------------------
    if (do_per_variety) {
      nv <- tds_per_bin_nulls(scores[[p]], assignments[[p]])
      tv <- vapply(nv, function(v) tds_threshold_from_null(v, target_fpr),
                   numeric(1))
      per_variety[[p]] <- data.frame(
        pipeline  = p,
        bin       = names(tv),
        threshold = round(as.numeric(tv), 5),
        pooled    = round(recommended[[p]], 5),
        ratio     = round(as.numeric(tv) / recommended[[p]], 2),
        null_n    = vapply(nv, length, integer(1)),
        stringsAsFactors = FALSE)
    }
  }

  table_out <- do.call(rbind, rows)
  table_out <- table_out[order(table_out$pipeline, table_out$threshold), ]

  # --- 4.8 write the table ----------------------------------------------------
  table_path <- file.path(score_dir, "Threshold_Decision_Table.csv")
  write.csv(table_out, table_path, row.names = FALSE, na = "")

  message("\n--- Threshold_Decision_Table.csv ---")
  print(table_out, row.names = FALSE)

  if (do_per_variety && length(per_variety) > 0) {
    pv <- do.call(rbind, per_variety)
    write.csv(pv, file.path(score_dir, "Threshold_Decision_Per_Variety.csv"),
              row.names = FALSE, na = "")

    message("\n--- per-variety thresholds at FPR ", target_fpr,
            " (DIAGNOSTIC ONLY) ---")
    message("ratio is the bin's own threshold divided by the pooled one. Values")
    message("clustered near 1 say a single number is adequate; a wide spread is")
    message("the argument for a per-variety rule, which needs its own case.")
    for (p in names(per_variety)) {
      r <- per_variety[[p]]$ratio
      message(sprintf("  %-18s ratio range %.2f - %.2f", p, min(r), max(r)))
    }
  }

  # --- 4.9 the plot -----------------------------------------------------------
  # One panel per pipeline: the farmer best-match distribution in black, the
  # unrelated-pair null shaded in red, the recommended cut dashed. If the black
  # curve does not clear the red one, no threshold can rescue that pipeline.
  plot_path <- file.path(score_dir, "Plot_Threshold_Decision.pdf")
  pdf(plot_path, width = 10, height = 3.4 * length(pipelines))
  par(mfrow = c(length(pipelines), 1), mar = c(4, 4, 3, 1))

  for (p in pipelines) {

    fb  <- dist_matrix[, p]
    nul <- nulls[[p]]
    hi  <- as.numeric(quantile(c(fb, nul), 0.98, na.rm = TRUE))

    d_null   <- density(nul[nul <= hi])
    d_farmer <- density(fb[fb <= hi])

    plot(d_farmer, xlim = c(0, hi), ylim = c(0, max(d_farmer$y, d_null$y)),
         main = p, xlab = "best-match distance", ylab = "density", lwd = 2)
    polygon(d_null, col = rgb(0.80, 0.20, 0.20, 0.18),
            border = rgb(0.80, 0.20, 0.20, 0.60))
    lines(d_farmer, lwd = 2)

    abline(v = recommended[[p]], lwd = 2, lty = 2)

    legend("topright", bty = "n", cex = 0.85,
           legend = c("farmer best match",
                      "unrelated pairs (null)",
                      sprintf("FPR %s%% -> %.4f",
                              format(100 * target_fpr, trim = TRUE),
                              recommended[[p]])),
           lwd = c(2, 6, 2), lty = c(1, 1, 2),
           col = c("black", rgb(0.80, 0.20, 0.20, 0.35), "black"))
  }
  dev.off()

  # --- 4.10 the paste-ready block --------------------------------------------
  message("\n--- Suggested block, at FPR ", target_fpr, " ---")
  message("Copy into config.yml only if the table and the plot support it:\n")
  message("thresholds:")
  for (p in pipelines) {
    message(sprintf("  %-18s %.4f", paste0(p, ":"), recommended[[p]]))
  }

  message("\nwrote:")
  message("  ", table_path)
  if (do_per_variety && length(per_variety) > 0) {
    message("  ", file.path(score_dir, "Threshold_Decision_Per_Variety.csv"))
  }
  message("  ", plot_path)

  invisible(list(table       = table_out,
                 recommended = recommended,
                 per_variety = per_variety))
}
