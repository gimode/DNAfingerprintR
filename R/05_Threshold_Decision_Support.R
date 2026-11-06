# ==============================================================================
# Title:       Threshold decision support (step 3.5)
# Author:      Davis Gimode
# Description: This script suggests a distance threshold for each pipeline
#              from the farmer data, at a false-positive rate you choose.
#
# Workflow:
#   1. Defaults
#   2. Small helpers
#   3. Empirical null
#   4. Run decision support
#
# Step 3 measures every farmer sample against every reference bin. Only one bin
# can be a sample's variety, so the distances to all the other bins show what
# an unrelated pair looks like. A threshold set at the 2nd percentile of those
# distances accepts 2% of unrelated pairs.
#
# Nothing is written to config.yml; the table and plot are there to inform the
# value you enter.
#
# Inputs:  03_Score_Calculation_Output/Variety_Level_Scores_<pipeline>.csv
#          Reference_Signatures.csv, Threshold_Suggestions.csv and the
#          metadata file (optional)
# Outputs: Threshold_Decision_Table.csv, Threshold_Decision_Per_Variety.csv and
#          Plot_Threshold_Decision.pdf in 03_Score_Calculation_Output/
# ==============================================================================


# 1. Defaults ------------------------------------------------------------------
# Each setting can be changed in the threshold_support block of config.yml

TDS_DEFAULTS <- list(

  # Share of unrelated pairs a threshold may accept
  target_fpr = 0.02,

  # Other rates shown in the table for comparison
  fpr_grid = c(0.005, 0.01, 0.02, 0.03, 0.05),

  # Remove each bin's nearest neighbour from the null. FALSE keeps the closest
  # (hardest) pairs in, which gives a stricter threshold.
  exclude_nearest_neighbour = FALSE,

  # Also report a threshold per bin (diagnostic only)
  per_variety_diagnostic = TRUE,

  # Build the table on every run, not only at the pause
  always = FALSE,

  # Label check: sources whose purported variety is reliable enough to score
  # against. Choose them before looking at agreement rates. NULL skips it.
  trusted_sources = NULL,

  # Name pairs counted as "Similar" rather than "Different"
  similar_families = NULL,

  # Consensus values that mean "no call"
  no_consensus = c("None", "Unassigned")
)


# 2. Small helpers -------------------------------------------------------------

# Read a score table with sample IDs as text
tds_read <- function(path) {
  read.csv(path, stringsAsFactors = FALSE,
           colClasses = c(Farmer_Sample_ID = "character"))
}

# One setting: config first, then the default
tds_opt <- function(config, name) {
  user <- config$threshold_support[[name]]
  if (is.null(user)) TDS_DEFAULTS[[name]] else user
}

# Best bin for each sample. No threshold is used here, so the null built from
# the remaining bins does not depend on any cut-off.
tds_best_match <- function(scores) {
  o <- scores[order(scores$Farmer_Sample_ID, scores$Distance), ]
  o[!duplicated(o$Farmer_Sample_ID), ]
}

# Youden's J at one cut-point (sensitivity + specificity - 1)
tds_youden_j <- function(score, positive, cut) {
  if (!any(positive) || !any(!positive)) return(NA_real_)
  mean(score[positive]  <= cut, na.rm = TRUE) -
  mean(score[!positive] <= cut, na.rm = TRUE)
}

# Drop analyst variant suffixes ("LONGE5 var b" -> "LONGE5")
tds_strip_variant <- function(x) sub("[[:space:]]+var[[:space:]]+[a-z]$", "", x)

# Compare the purported variety with the call: Same, Similar or Different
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

# Majority label across the pipelines' best matches, used to group the per-bin
# diagnostics before step 4 has run
tds_consensus_label <- function(label_matrix, no_consensus) {

  apply(label_matrix, 1, function(labels) {
    labels <- labels[!is.na(labels)]
    if (length(labels) == 0) return(no_consensus[1])

    tab <- sort(table(labels), decreasing = TRUE)
    if (as.integer(tab[1]) > length(labels) / 2) names(tab)[1] else no_consensus[1]
  })
}


# 3. Empirical null ------------------------------------------------------------

# Pooled null for one pipeline: distances of every (sample, bin) pair where the
# bin is not the sample's best match
tds_pooled_null <- function(scores, assignment, nearest_map = NULL,
                            exclude_nearest = FALSE) {

  d <- merge(scores, assignment, by = "Farmer_Sample_ID")
  d <- d[d$Representative_Label != d$assigned_label, ]

  # Optionally drop the assigned bin's nearest neighbour (see defaults)
  if (exclude_nearest && !is.null(nearest_map)) {
    nn <- nearest_map$nearest[match(d$assigned_label, nearest_map$label)]
    d  <- d[is.na(nn) | d$Representative_Label != nn, ]
  }

  d$Distance[is.finite(d$Distance)]
}

# Per-bin null: distances to bin v of every sample not assigned to v
tds_per_bin_nulls <- function(scores, assignment) {

  d <- merge(scores, assignment, by = "Farmer_Sample_ID")
  d <- d[d$Representative_Label != d$assigned_label, ]

  split(d$Distance, d$Representative_Label)
}

# Threshold = the target_fpr quantile of the null
tds_threshold_from_null <- function(null_values, target_fpr) {
  if (length(null_values) == 0) return(NA_real_)
  as.numeric(quantile(null_values, target_fpr, na.rm = TRUE))
}


# 4. Run decision support ------------------------------------------------------

# Build the decision table, per-variety diagnostic and plot from a config list
run_threshold_decision_support <- function(config) {

  # Settings
  target_fpr      <- tds_opt(config, "target_fpr")
  fpr_grid        <- sort(unique(c(tds_opt(config, "fpr_grid"), target_fpr)))
  exclude_nearest <- isTRUE(tds_opt(config, "exclude_nearest_neighbour"))
  do_per_variety  <- isTRUE(tds_opt(config, "per_variety_diagnostic"))
  trusted_sources <- tds_opt(config, "trusted_sources")
  no_consensus    <- tds_opt(config, "no_consensus")

  # similar_families comes from YAML as a list of pairs
  similar_families <- tds_opt(config, "similar_families")
  if (is.null(similar_families)) similar_families <- list()
  similar_families <- lapply(similar_families, as.character)

  score_dir <- file.path(config$output_dir, "03_Score_Calculation_Output")
  ref_dir   <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  val_dir   <- file.path(config$output_dir, "02_Threshold_Validation_Output")

  # Pipelines with score files on disk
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

  # Load the score tables and best matches
  scores      <- list()
  assignments <- list()
  best_dist   <- list()   # sample -> best distance
  best_label  <- list()   # sample -> best bin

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

  # One row per sample, in a fixed order, so the pipelines line up
  sample_ids <- sort(unique(unlist(lapply(assignments, `[[`, "Farmer_Sample_ID"))))

  label_matrix <- sapply(pipelines, function(p) best_label[[p]][sample_ids])
  label_matrix <- matrix(label_matrix, nrow = length(sample_ids),
                         dimnames = list(sample_ids, pipelines))

  dist_matrix  <- sapply(pipelines, function(p) as.numeric(best_dist[[p]][sample_ids]))
  dist_matrix  <- matrix(dist_matrix, nrow = length(sample_ids),
                         dimnames = list(sample_ids, pipelines))

  consensus <- tds_consensus_label(label_matrix, no_consensus)

  message("samples   : ", length(sample_ids))

  # Nearest-neighbour map per pipeline. Reference_Signatures.csv has one block
  # per pipeline, so it is filtered by pipeline first.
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

  # Step 2 candidates, for comparison
  own <- NULL
  sugg_path <- file.path(val_dir, "Threshold_Suggestions.csv")
  if (file.exists(sugg_path)) own <- read.csv(sugg_path, stringsAsFactors = FALSE)

  # Optional label check against trusted sources. Reported as Youden's J only,
  # never used to choose the value.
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

  # Score every candidate threshold for every pipeline
  rows        <- list()
  per_variety <- list()
  recommended <- setNames(rep(NA_real_, length(pipelines)), pipelines)
  nulls       <- list()

  for (p in pipelines) {

    farmer_best <- dist_matrix[, p]

    null_p <- tds_pooled_null(scores[[p]], assignments[[p]],
                              nearest_maps[[p]], exclude_nearest)
    nulls[[p]] <- null_p

    # Candidates from the FPR grid
    cand <- data.frame(
      candidate = sprintf("null FPR %s%%", format(100 * fpr_grid, trim = TRUE)),
      threshold = vapply(fpr_grid,
                         function(a) tds_threshold_from_null(null_p, a),
                         numeric(1)),
      stringsAsFactors = FALSE)

    # Candidates suggested by step 2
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

    # The value currently in config.yml, if it is a number
    current <- config$thresholds[[p]]
    if (!is.null(current) && is.numeric(current)) {
      cand <- rbind(cand, data.frame(candidate = "currently in config.yml",
                                     threshold = as.numeric(current),
                                     stringsAsFactors = FALSE))
    }

    # Spread of pass rates across bins. A large SD means the threshold favours
    # some varieties over others.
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

        # share of unrelated pairs this cut accepts
        null_fpr     = round(mean(null_p <= t, na.rm = TRUE), 4),

        # share of farmer samples it passes
        farmer_pass  = round(mean(farmer_best <= t, na.rm = TRUE), 3),

        # evenness across varieties (lower is more even)
        bin_pass_sd  = round(bin_pass_sd(t), 1),

        # label-check columns, blank without trusted sources
        pc_retention = if (is.null(check)) NA_real_ else
                         round(mean(farmer_best[check$rows][check$y] <= t,
                                    na.rm = TRUE), 3),
        youden_J     = if (is.null(check)) NA_real_ else
                         round(tds_youden_j(farmer_best[check$rows],
                                            check$y, t), 3),
        stringsAsFactors = FALSE)
    }

    recommended[p] <- tds_threshold_from_null(null_p, target_fpr)

    # Per-variety diagnostic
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

  # Write the table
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

  # Plot: farmer best-match distances (black), the null (red) and the
  # suggested cut (dashed), one panel per pipeline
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

  # Print a block ready to paste into config.yml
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
