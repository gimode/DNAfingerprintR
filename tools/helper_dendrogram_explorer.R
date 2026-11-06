# ==============================================================================
# HELPER: helper_dendrogram_explorer.R   (NOT part of the pipeline)
# ==============================================================================
# Author: Bioinformatics Analyst
#
# PURPOSE
# -------
# A breeder-facing tool for interrogating the reference dendrogram and deciding
# which named varieties are genuinely synonymous. It reads the outputs of
# step 1, lets you cut the tree ADAPTIVELY - a different height per material
# class, because an inbred hybrid and an open-pollinated population cannot
# share a threshold - and writes a decision file that step 1 then honours.
#
# WHY THIS IS SEPARATE FROM THE PIPELINE
# --------------------------------------
# The pipeline must stay deterministic and reproducible: one config, one result.
# Judgement calls belong in a tool a human drives. The only thing this helper
# writes back is the decision file, so it can never desynchronise from the
# pipeline - and because the decision is a versionable CSV rather than something
# typed at a prompt, the curation becomes auditable.
#
# initial_synonym_threshold in config.yml is left alone; this helper's adaptive
# heights are its own thing.
#
# USAGE
# -----
#   source("tools/helper_dendrogram_explorer.R")
#   explore_reference_dendrogram()             # uses config.yml
#
# Non-interactive sessions simply write the suggested decisions and the plots.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(reshape2)
  library(dendextend)
  library(RColorBrewer)
})

# The pipeline's shared functions and the curation evidence machinery.
invisible(lapply(sort(list.files("R", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)), source))


# ==============================================================================
# SECTION 1: MATERIAL CLASSES
# ==============================================================================
# Class is inferred from the variety-name prefix, which is how these panels are
# actually named ("3WH REF ...", "OPV REF ...", "OPVxOPV REF ...", "LOCAL ...").
# Override with a two-column CSV (reference_variety, material_class) if your
# naming does not follow a pattern.
# ==============================================================================

infer_material_class <- function(variety_names, override_file = NULL) {

  cls <- rep("OTHER", length(variety_names))

  # Order matters: OPVxOPV must be tested before OPV.
  cls[grepl("^\\s*OPVxOPV", variety_names, ignore.case = TRUE)] <- "OPVxOPV"
  cls[grepl("^\\s*OPV",     variety_names, ignore.case = TRUE) & cls == "OTHER"] <- "OPV"
  cls[grepl("LOCAL",        variety_names, ignore.case = TRUE)] <- "LOCAL"
  cls[grepl("^\\s*[0-9]?WH|HYBRID|^\\s*3WH", variety_names, ignore.case = TRUE)] <- "HYBRID"

  names(cls) <- variety_names

  if (!is.null(override_file) && file.exists(override_file)) {
    ov <- read_csv_ids_as_character(override_file)
    if (all(c("reference_variety", "material_class") %in% colnames(ov))) {
      hit <- intersect(names(cls), ov$reference_variety)
      cls[hit] <- ov$material_class[match(hit, ov$reference_variety)]
      cat(paste0("  - Applied ", length(hit), " class overrides from ", override_file, "\n"))
    }
  }

  cls
}


# --- Data-driven starting height for each class ------------------------------
# Each class is given a height derived from its OWN within-variety spread,
# inflated a little so genuine replicates stay together, and capped at half the
# typical distance between different varieties of that class - the same safety
# rule the signatures use.
#
# The within-class statistic is TWO-STAGE: one value per variety first, then the
# median across varieties. Pooling raw pairs would let a single heterogeneous
# accession with many replicates dictate the height for its whole class, which
# is precisely the mistake the signature code was corrected for.
suggest_class_heights <- function(nei_dist, meta, tip_class,
                                  inflate = 1.25, cap_alpha = 0.5) {

  long <- reshape2::melt(as.matrix(nei_dist),
                         varnames = c("s1", "s2"), value.name = "distance") %>%
    mutate(s1 = as.character(s1), s2 = as.character(s2)) %>%
    filter(s1 < s2, !is.na(distance)) %>%
    mutate(
      v1 = meta$reference[match(s1, meta$short_name)],
      v2 = meta$reference[match(s2, meta$short_name)]
    ) %>%
    mutate(c1 = tip_class[v1], c2 = tip_class[v2])

  within  <- long %>% filter(v1 == v2)
  between <- long %>% filter(v1 != v2, c1 == c2)

  per_variety <- within %>%
    group_by(material_class = c1, variety = v1) %>%
    summarise(variety_q90 = quantile(distance, 0.9, na.rm = TRUE, names = FALSE),
              n_pairs = n(), .groups = "drop")

  w <- per_variety %>%
    group_by(material_class) %>%
    summarise(
      within_q90    = median(variety_q90, na.rm = TRUE),
      within_q90_max = max(variety_q90, na.rm = TRUE),
      n_varieties   = n(),
      n_pairs       = sum(n_pairs),
      .groups = "drop"
    )

  b <- between %>%
    group_by(material_class = c1) %>%
    summarise(between_p10 = quantile(distance, 0.10, na.rm = TRUE, names = FALSE),
              .groups = "drop")

  w %>%
    left_join(b, by = "material_class") %>%
    mutate(
      suggested_height = pmin(within_q90 * inflate,
                              cap_alpha * between_p10, na.rm = TRUE)
    )
}


# ==============================================================================
# SECTION 2: ADAPTIVE TREE CUTTING
# ==============================================================================
# cutree() applies ONE height to the whole tree. Here each merge is judged
# against the height allowed for the material classes it involves, walking the
# merges in increasing height order:
#
#   - a merge is accepted only if its height is within the allowance of the
#     TIGHTEST class present (conservative, so a hybrid is never dragged into an
#     OPV-sized bin)
#   - once a merge is rejected the resulting node is sealed, and any later merge
#     touching it is rejected too, so the components below stay as separate bins
#
# The result is the set of maximal accepted clusters.
# ==============================================================================

adaptive_cutree <- function(hc, node_tips, tip_variety, tip_class, class_heights) {

  n_tips  <- length(hc$order)
  n_nodes <- nrow(hc$merge)

  # Simple union-find over tips.
  parent <- seq_len(n_tips)
  find <- function(i) { while (parent[i] != i) i <- parent[i]; i }
  join <- function(i, j) { parent[find(i)] <<- find(j) }

  sealed <- rep(FALSE, n_nodes)
  n_rejected <- 0

  for (k in seq_len(n_nodes)) {

    left  <- hc$merge[k, 1]
    right <- hc$merge[k, 2]

    blocked <- (left  > 0 && sealed[left]) || (right > 0 && sealed[right])

    tips <- node_tips[[k]]
    classes <- unique(tip_class[tip_variety[tips]])
    allowed <- suppressWarnings(min(as.numeric(class_heights[classes]), na.rm = TRUE))

    if (!blocked && is.finite(allowed) && hc$height[k] <= allowed) {
      for (t in tips[-1]) join(t, tips[1])
    } else {
      sealed[k] <- TRUE
      n_rejected <- n_rejected + 1
    }
  }

  clusters <- vapply(seq_len(n_tips), find, integer(1))
  clusters <- as.integer(factor(clusters))
  names(clusters) <- hc$labels

  attr(clusters, "n_rejected_merges") <- n_rejected
  clusters
}


# --- Build the same proposal structure that script 01 uses ------------------
proposal_from_clusters <- function(clusters, meta) {

  cluster_map <- data.frame(
    short_name = names(clusters),
    cluster_id = as.integer(clusters),
    stringsAsFactors = FALSE
  ) %>%
    left_join(select(meta, short_name, reference), by = "short_name")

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

  list(cluster_map = cluster_map,
       representative_labels = representative_labels,
       lookup = lookup)
}


# ==============================================================================
# SECTION 3: DIAGNOSTIC OUTPUT
# ==============================================================================

plot_adaptive_dendrogram <- function(hc, proposal, meta, class_heights,
                                     tip_class, out_file) {

  dend <- as.dendrogram(hc)

  sample_to_bin <- proposal$cluster_map %>%
    left_join(proposal$representative_labels, by = "cluster_id") %>%
    select(short_name, representative_label)

  bins <- sort(unique(sample_to_bin$representative_label))
  base_pal <- RColorBrewer::brewer.pal(min(max(length(bins), 3), 8), "Dark2")
  pal <- colorRampPalette(base_pal)(length(bins))
  names(pal) <- bins

  ordered <- meta[hc$order, ] %>% left_join(sample_to_bin, by = "short_name")

  dend <- dend %>%
    set("labels", paste0(ordered$reference, "  [", ordered$representative_label, "]")) %>%
    set("labels_col", pal[ordered$representative_label]) %>%
    set("labels_cex", 0.7)

  pdf(out_file, width = 20, height = max(15, nrow(meta) * 0.1))
  par(mar = c(5, 4, 4, 18))
  plot(dend, horiz = TRUE,
       main = "Adaptive clustering of references (per-class cut heights)")

  # One reference line per class, so the differing allowances are visible.
  cls_cols <- c(HYBRID = "#0072B2", OPV = "#D55E00",
                OPVxOPV = "#009E73", LOCAL = "#CC79A7", OTHER = "grey40")
  for (cl in names(class_heights)) {
    abline(v = class_heights[[cl]],
           col = ifelse(cl %in% names(cls_cols), cls_cols[[cl]], "grey40"),
           lty = 2, lwd = 1.5)
  }
  legend("topleft",
         legend = paste0(names(class_heights), " = ", round(unlist(class_heights), 4)),
         col = ifelse(names(class_heights) %in% names(cls_cols),
                      cls_cols[names(class_heights)], "grey40"),
         lty = 2, lwd = 1.5, bty = "n", cex = 0.9, title = "Cut height by class")
  dev.off()

  cat(paste0("  - Dendrogram written to ", out_file, "\n"))
}


print_bin_summary <- function(proposal, tip_class) {

  merges <- proposal$lookup %>% filter(reference_variety != representative_label)

  cat(paste0("\n  Bins: ", dplyr::n_distinct(proposal$lookup$representative_label),
             " from ", nrow(proposal$lookup), " named varieties",
             "   (", nrow(merges), " merges proposed)\n"))

  if (nrow(merges) > 0) {
    by_class <- merges %>%
      mutate(material_class = tip_class[reference_variety]) %>%
      count(material_class, name = "merges")
    print(as.data.frame(by_class))
  }
}


# ==============================================================================
# SECTION 4: MAIN ENTRY POINT
# ==============================================================================

explore_reference_dendrogram <- function(config = NULL,
                                        class_override_file = NULL) {

  if (is.null(config)) {
    if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is missing. Run source(\"tools/install_packages.R\") first.")
    config <- yaml::read_yaml("config.yml")
  }

  in_dir  <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  out_dir <- file.path(config$output_dir, "Curation_Explorer_Output")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  cat("========================================================\n")
  cat("--- REFERENCE DENDROGRAM EXPLORER ---\n")
  cat("========================================================\n\n")

  # --- Load step 1 outputs ------------------------------------------------
  nei_path <- file.path(in_dir, "Reference_Matrix_Nei.csv")
  if (!file.exists(nei_path)) {
    nei_path <- file.path(in_dir, "Reference_Nei_Distance_Matrix.csv")
  }
  if (!file.exists(nei_path)) {
    stop("No reference Nei matrix found. Run step 1 first.")
  }

  nei_dist <- read_square_matrix(nei_path)

  metadata <- read_csv_ids_as_character(config$metadata_file)
  if (!is.null(config$ref_names_with_reps) &&
      config$ref_names_with_reps %in% colnames(metadata)) {
    metadata$reference <- metadata[[config$ref_names_with_reps]]
  }

  meta <- metadata %>%
    filter(reference != "None", short_name %in% rownames(nei_dist)) %>%
    mutate(short_name = as.character(short_name))

  # Align to the matrix order so hc$order indexes meta correctly.
  nei_dist <- nei_dist[meta$short_name, meta$short_name, drop = FALSE]


  other_matrices <- list(Nei = nei_dist)
  for (m in c("IBS", "Allele_Fraction")) {
    p <- file.path(in_dir, paste0("Reference_Matrix_", m, ".csv"))
    if (file.exists(p)) {
      other_matrices[[m]] <- read_square_matrix(p)
    }
  }

  cat(paste0("  - ", nrow(meta), " reference samples across ",
             dplyr::n_distinct(meta$reference), " named varieties\n"))

  # --- Tree and class assignment -----------------------------------------
  hc        <- hclust(as_hclust_safe_dist(nei_dist, "reference Nei matrix"),
                      method = "complete")
  node_tips <- build_node_tips(hc)

  varieties <- sort(unique(meta$reference))
  tip_class <- infer_material_class(varieties, class_override_file)

  cat("\n  Material classes detected:\n")
  print(table(tip_class))

  suggestions <- suggest_class_heights(nei_dist, meta, tip_class)
  cat("\n  Data-driven starting heights:\n")
  print(as.data.frame(suggestions), digits = 4)

  # A named NUMERIC vector, not a list: adaptive_cutree() takes min() across the
  # classes present in a node, and min() on a list sublist is an error.
  class_heights <- setNames(suggestions$suggested_height, suggestions$material_class)

  # Any class without its own within-variety pairs borrows the tightest value.
  tightest <- suppressWarnings(min(class_heights, na.rm = TRUE))
  for (cl in unique(tip_class)) {
    if (!(cl %in% names(class_heights)) || !is.finite(class_heights[[cl]])) {
      class_heights[[cl]] <- tightest
    }
  }

  # --- Evidence that does not depend on the cut --------------------------
  tip_variety   <- meta$reference
  tip_varieties <- meta$reference[hc$order]

  melted_within <- reshape2::melt(nei_dist, varnames = c("s1", "s2"),
                                  value.name = "distance") %>%
    mutate(s1 = as.character(s1), s2 = as.character(s2)) %>%
    filter(s1 < s2) %>%
    mutate(
      reference1 = meta$reference[match(s1, meta$short_name)],
      reference2 = meta$reference[match(s2, meta$short_name)]
    ) %>%
    filter(reference1 == reference2)

  ccfg   <- config$curation %||% list()
  purity <- score_variety_purity(melted_within, tip_varieties, ccfg)

  boot_support <- NULL
  if ((ccfg$n_bootstrap %||% 0) > 0) {
    cat("\n  (bootstrap support is computed by step 1; skipped here for speed)\n")
  }

  # --- The loop -----------------------------------------------------------
  repeat {

    clusters   <- adaptive_cutree(hc, node_tips, tip_variety, tip_class, class_heights)
    proposal   <- proposal_from_clusters(clusters, meta)
    candidates <- assign_verdicts(
      build_synonym_candidates(proposal, nei_dist, meta, hc, node_tips,
                               tip_varieties, purity, boot_support,
                               other_matrices, ccfg),
      ccfg
    )

    cat("\n--------------------------------------------------------\n")
    cat("  Current cut heights:\n")
    for (cl in names(class_heights)) {
      cat(paste0("    ", format(cl, width = 10), " ", round(class_heights[[cl]], 5), "\n"))
    }

    print_bin_summary(proposal, tip_class)

    if (!is.null(candidates) && nrow(candidates) > 0) {
      cat("\n  Verdicts:\n")
      print(table(candidates$Verdict))
      cat("\n")
      print(as.data.frame(
        candidates %>%
          filter(Proposal_Type == "MERGE") %>%
          select(candidate_synonym, proposed_representative, n_samples_synonym,
                 R_consensus, interleaving_score, separability_auc, Verdict)
      ), digits = 3)
    } else {
      cat("\n  No merge candidates at these heights.\n")
    }

    if (!interactive()) {
      cat("\n  Non-interactive session: accepting these heights.\n")
      break
    }

    cat("\n  Options:\n")
    cat("    <class> <height>   set one class's height (e.g. 'HYBRID 0.06')\n")
    cat("    plot               write the dendrogram at the current heights\n")
    cat("    w                  write the decision file and finish\n")
    cat("    q                  quit without writing\n")

    ans <- trimws(readline("  > "))

    if (tolower(ans) == "q") { cat("  Aborted; nothing written.\n"); return(invisible(NULL)) }

    if (tolower(ans) == "plot") {
      plot_adaptive_dendrogram(hc, proposal, meta, class_heights, tip_class,
                               file.path(out_dir, "Adaptive_Dendrogram.pdf"))
      next
    }

    if (tolower(ans) == "w") break

    parts <- strsplit(ans, "\\s+")[[1]]
    if (length(parts) == 2) {
      cl <- toupper(parts[1])
      hv <- suppressWarnings(as.numeric(parts[2]))
      if (cl %in% names(class_heights) && !is.na(hv) && hv > 0) {
        class_heights[[cl]] <- hv
      } else {
        cat("  (unrecognised - class must be one of: ",
            paste(names(class_heights), collapse = ", "), ")\n", sep = "")
      }
    } else {
      cat("  (unrecognised input)\n")
    }
  }

  # --- Write the outputs -------------------------------------------------
  plot_adaptive_dendrogram(hc, proposal, meta, class_heights, tip_class,
                           file.path(out_dir, "Adaptive_Dendrogram.pdf"))

  write.csv(
    data.frame(material_class = names(class_heights),
               cut_height = unlist(class_heights),
               stringsAsFactors = FALSE),
    file.path(out_dir, "Chosen_Cut_Heights.csv"), row.names = FALSE
  )

  if (!is.null(candidates) && nrow(candidates) > 0) {

    # Pre-fill the decision from the evidence, and deliberately leave the
    # genuinely ambiguous rows BLANK so a breeder has to look at them.
    decisions <- candidates %>%
      mutate(
        Breeder_Decision = case_when(
          Proposal_Type == "SPLIT"               ~ "",
          grepl("^STRONG", Verdict)              ~ "MERGE",
          grepl("^PROBABLE", Verdict)            ~ "MERGE",
          grepl("^UNRESOLVABLE COMPLEX", Verdict) ~ "MERGE",
          grepl("^DISTINCT", Verdict)            ~ "KEEP",
          grepl("^LIKELY DISTINCT", Verdict)     ~ "KEEP",
          grepl("^UNRESOLVED", Verdict)          ~ "KEEP",
          grepl("^IMPURE", Verdict)              ~ "",
          TRUE                                   ~ ""      # AMBIGUOUS -> breeder
        )
      )

    dec_path <- config$curation$decision_file %||% file.path("data", "Synonym_Decisions.csv")
    dir.create(dirname(dec_path), recursive = TRUE, showWarnings = FALSE)
    write.csv(decisions, dec_path, row.names = FALSE)

    n_blank <- sum(decisions$Breeder_Decision == "")
    cat(paste0("\n  - Decision file written to ", dec_path, "\n"))
    cat(paste0("    ", nrow(decisions) - n_blank, " rows pre-filled from the evidence; ",
               n_blank, " left blank for you to decide.\n"))
    cat("    Fill those in, then re-run step 1 with force_recalculate: true.\n")
  }

  cat("\n--- EXPLORER COMPLETE ---\n")
  invisible(list(class_heights = class_heights,
                 proposal = proposal,
                 candidates = candidates))
}


# ==============================================================================
# MANUAL RUN
# ==============================================================================
if (FALSE) {
  source("tools/helper_dendrogram_explorer.R")
  explore_reference_dendrogram()
}
