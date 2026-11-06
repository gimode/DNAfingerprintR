# ==============================================================================
# HANDOVER PREPROCESSING   (NOT part of the pipeline)
# ==============================================================================
# Author: Bioinformatics Analyst
#
# PURPOSE
# -------
# Turns the 109-column technical output into something that can be handed to
# economists, and provides the sensitivity analysis needed to know how much the
# result depends on any one pipeline.
#
# It is deliberately CONSERVATIVE:
#   - read-only with respect to every existing pipeline output
#   - no re-scoring; every distance is taken as the pipeline computed it
#   - the consensus is re-derived using the pipeline's OWN calculate_tier(),
#     called verbatim, so a re-derived tier means exactly what a pipeline tier
#     means
#   - writes only into its own output folder
#   - refuses to write the handover file if an integrity check fails, rather
#     than passing a silent problem downstream
#
# The filename deliberately has NO numeric prefix, so Run_pipeline.R's
# "^[0-9]{2}_" source glob never picks it up.
#
# USAGE
# -----
#   source("handover_preprocessing.R")
#
#   # scenario table only, no files rewritten
#   run_handover_preprocessing(scenarios_only = TRUE)
#
#   # full handover using every pipeline
#   run_handover_preprocessing()
#
#   # full handover dropping the external pipeline
#   run_handover_preprocessing(keep_pipelines = c("Nei", "IBS", "Allele_Fraction"))
#
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(reshape2)
  library(RColorBrewer)
  library(dendextend)
})

# The pipeline's shared functions: read_csv_ids_as_character(), calculate_tier(),
# calc_nei_distance(), as_hclust_safe_dist(), generate_diagnostic_dendrogram().
# Reused rather than reimplemented, so the two can never disagree.
invisible(lapply(sort(list.files("R", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)), source))


# ==============================================================================
# SECTION 1: LOADING AND INTEGRITY CHECKS
# ==============================================================================

load_handover_inputs <- function(config) {

  d1 <- file.path(config$output_dir, "01_Reference_Characterization_Output")
  d2 <- file.path(config$output_dir, "02_Threshold_Validation_Output")
  d3 <- file.path(config$output_dir, "03_Score_Calculation_Output")
  d4 <- file.path(config$output_dir, "04_Classification_Output")

  report_path <- file.path(d4, "Final_Comprehensive_Report.csv")
  lookup_path <- file.path(d1, "Reference_Set_Lookup_Table.csv")

  if (!file.exists(report_path)) stop("Final_Comprehensive_Report.csv not found. Run the pipeline first.")
  if (!file.exists(lookup_path)) stop("Reference_Set_Lookup_Table.csv not found. Run step 1 first.")

  cat("--- Loading pipeline outputs (read-only) ---\n")

  out <- list(
    dirs       = list(d1 = d1, d2 = d2, d3 = d3, d4 = d4),
    report     = read_csv_ids_as_character(report_path),
    lookup     = read_csv_ids_as_character(lookup_path),
    signatures = if (file.exists(file.path(d1, "Reference_Signatures.csv")))
                   read_csv_ids_as_character(file.path(d1, "Reference_Signatures.csv")) else NULL,
    loo        = if (file.exists(file.path(d2, "LOO_Validation_Detail.csv")))
                   read_csv_ids_as_character(file.path(d2, "LOO_Validation_Detail.csv")) else NULL,
    suggestions = if (file.exists(file.path(d2, "Threshold_Suggestions.csv")))
                   read_csv_ids_as_character(file.path(d2, "Threshold_Suggestions.csv")) else NULL,
    metadata   = read_csv_ids_as_character(config$metadata_file)
  )

  if (!is.null(config$ref_names_with_reps) &&
      config$ref_names_with_reps %in% colnames(out$metadata)) {
    out$metadata$reference <- out$metadata[[config$ref_names_with_reps]]
  }

  cat(paste0("  - report: ", nrow(out$report), " samples x ", ncol(out$report), " columns\n"))
  cat(paste0("  - lookup: ", nrow(out$lookup), " named varieties in ",
             dplyr::n_distinct(out$lookup$representative_label), " bins\n"))

  out
}


# --- Which pipelines are present in the report? ------------------------------
detect_pipelines <- function(report) {
  labs <- grep("^Label_", colnames(report), value = TRUE)
  sub("^Label_", "", labs)
}


# --- Integrity check --------------------------------------------------------
# Guards the specific failure mode that arises from hand-editing
# Reference_Set_Lookup_Table.csv: script 03 has a
# coalesce(representative_label, reference_variety) fallback, so a variety whose
# lookup row is missing or whose representative_label cell is blank silently
# becomes its OWN bin - a bin that does not exist in the dictionary. The symptom
# downstream is a Consensus_Label with no Consensus_Synonyms.
#
# The lookup table is a DERIVED output and is overwritten by every non-cached
# step 1 run. Curation decisions belong in data/Synonym_Decisions.csv, which is
# an input and is therefore durable.
check_handover_integrity <- function(inputs, allow_orphans = FALSE) {

  cat("\n--- Integrity checks ---\n")

  report <- inputs$report
  lookup <- inputs$lookup
  problems <- character(0)

  # 1. blank or missing representative labels in the lookup
  blank_rep <- lookup$reference_variety[
    is.na(lookup$representative_label) | trimws(lookup$representative_label) == ""
  ]
  if (length(blank_rep) > 0) {
    problems <- c(problems, paste0(
      length(blank_rep), " lookup row(s) have a blank representative_label: ",
      paste(utils::head(blank_rep, 8), collapse = ", ")))
  }

  # 2. consensus labels that are not bins in the lookup
  assigned <- setdiff(unique(na.omit(report$Consensus_Label)), c("None", "Unassigned", ""))
  orphans  <- setdiff(assigned, lookup$representative_label)

  if (length(orphans) > 0) {
    n_aff <- sum(report$Consensus_Label %in% orphans)
    problems <- c(problems, paste0(
      length(orphans), " consensus label(s) are NOT bins in the lookup table, affecting ",
      n_aff, " samples: ", paste(orphans, collapse = ", ")))
  }

  # 3. synonym string missing on an assigned sample
  if ("Consensus_Synonyms" %in% colnames(report)) {
    bad_syn <- report %>%
      filter(!is.na(Consensus_Label),
             !Consensus_Label %in% c("None", "Unassigned"),
             is.na(Consensus_Synonyms) | trimws(Consensus_Synonyms) == "")
    if (nrow(bad_syn) > 0) {
      problems <- c(problems, paste0(
        nrow(bad_syn), " assigned sample(s) have no Consensus_Synonyms string (bins: ",
        paste(unique(bad_syn$Consensus_Label), collapse = ", "), ")"))
    }
  }

  if (length(problems) == 0) {
    cat("  - PASS: every consensus label is a bin in the lookup table.\n")
    return(TRUE)
  }

  for (p in problems) cat(paste0("  - FAIL: ", p, "\n"))

  cat("\n  The usual cause is a hand-edited Reference_Set_Lookup_Table.csv.\n")
  cat("  That file is a DERIVED output and is rewritten by every non-cached step 1 run,\n")
  cat("  so edits are lost unpredictably. Put curation decisions in\n")
  cat("  data/Synonym_Decisions.csv instead (columns: candidate_synonym,\n")
  cat("  proposed_representative, Breeder_Decision) and re-run step 1 with\n")
  cat("  force_recalculate: true.\n")

  if (!allow_orphans) {
    stop("Integrity check failed; refusing to write a handover file. ",
         "Fix the curation, or re-run with allow_orphans = TRUE to proceed anyway.")
  }

  cat("\n  allow_orphans = TRUE: proceeding despite the above.\n")
  FALSE
}


# ==============================================================================
# SECTION 2: CONSENSUS RE-DERIVATION
# ==============================================================================
# The MAJORITY rule delegates to the pipeline's own calculate_tier(), unchanged,
# so a re-derived tier is identical in meaning to a pipeline tier.
#
# The PLURALITY variant exists because with an even number of pipelines a 2-2
# split has no majority BY ARITHMETIC. On the maize run 312 of 705 samples had
# exactly 2 of 4 pipelines agreeing and fell to Tier 4 for that reason alone.
# Plurality assigns when one label is strictly more common than any other, and
# declines only on a genuine tie. It is offered for sensitivity, not as a
# replacement.
# ==============================================================================

calculate_tier_plurality <- function(pass_vector, label_vector) {

  valid <- !is.na(label_vector)

  if (sum(valid) == 0) {
    return(list(Consensus_Label = "Unassigned", Tier = "Tier 4",
                Category = "Unassignable",
                N_Pipelines_Contributing = 0, N_Pipelines_Agreeing = 0))
  }

  labels <- label_vector[valid]
  passes <- pass_vector[valid]
  passes[is.na(passes)] <- FALSE

  n_total <- length(labels)
  n_pass  <- sum(passes)

  counts <- sort(table(labels), decreasing = TRUE)
  top    <- names(counts)[1]
  n_top  <- as.integer(counts[1])
  n_next <- if (length(counts) > 1) as.integer(counts[2]) else 0L

  unanimous <- n_top == n_total
  plurality <- n_top > n_next          # strictly more common than any rival

  all_pass <- n_pass == n_total
  all_fail <- n_pass == 0

  if (unanimous) {
    if (all_fail) return(list(Consensus_Label = top, Tier = "Tier 3",
                              Category = "Likely Novel",
                              N_Pipelines_Contributing = n_total, N_Pipelines_Agreeing = n_top))
    return(list(Consensus_Label = top, Tier = "Tier 1",
                Category = if (all_pass) "Clear Match" else "Clear Match (Weak)",
                N_Pipelines_Contributing = n_total, N_Pipelines_Agreeing = n_top))
  }

  if (plurality) {
    if (all_fail) return(list(Consensus_Label = top, Tier = "Tier 3",
                              Category = "Likely Novel (Weak)",
                              N_Pipelines_Contributing = n_total, N_Pipelines_Agreeing = n_top))
    return(list(Consensus_Label = top, Tier = "Tier 2",
                Category = if (all_pass) "Predominant Match" else "Predominant Match (Weak)",
                N_Pipelines_Contributing = n_total, N_Pipelines_Agreeing = n_top))
  }

  list(Consensus_Label = "None",
       Tier = "Tier 4",
       Category = if (n_pass > n_total / 2) "Complex Mixture" else "Unassignable",
       N_Pipelines_Contributing = n_total, N_Pipelines_Agreeing = n_top)
}


# --- Re-derive the consensus for one pipeline set and one rule ---------------
rederive_consensus <- function(report, keep, rule = c("majority", "plurality")) {

  rule <- match.arg(rule)

  label_cols <- paste0("Label_", keep)
  pass_cols  <- paste0("Pass_",  keep)

  missing <- setdiff(c(label_cols, pass_cols), colnames(report))
  if (length(missing) > 0) {
    stop("Report lacks columns: ", paste(missing, collapse = ", "))
  }

  label_mat <- as.matrix(report[, label_cols, drop = FALSE])
  pass_mat  <- as.matrix(report[, pass_cols,  drop = FALSE])

  fun <- if (rule == "majority") calculate_tier else calculate_tier_plurality

  res <- lapply(seq_len(nrow(report)), function(i) {
    fun(as.logical(pass_mat[i, ]), as.character(label_mat[i, ]))
  })

  data.frame(
    Farmer_Sample_ID         = report$Farmer_Sample_ID,
    Consensus_Label          = vapply(res, function(x) x$Consensus_Label, character(1)),
    Tier                     = vapply(res, function(x) x$Tier, character(1)),
    Category                 = vapply(res, function(x) x$Category, character(1)),
    N_Pipelines_Contributing = vapply(res, function(x) as.integer(x$N_Pipelines_Contributing), integer(1)),
    N_Pipelines_Agreeing     = vapply(res, function(x) as.integer(x$N_Pipelines_Agreeing), integer(1)),
    stringsAsFactors = FALSE
  )
}


# ==============================================================================
# SECTION 3: DROP-ONE SENSITIVITY
# ==============================================================================

build_sensitivity_table <- function(report, pipelines) {

  cat("\n--- Drop-one sensitivity ---\n")

  scenarios <- c(list(list(name = "(none: all pipelines)", keep = pipelines)),
                 lapply(pipelines, function(p) {
                   list(name = paste0("drop ", p), keep = setdiff(pipelines, p))
                 }))

  rows <- list()

  for (sc in scenarios) {
    if (length(sc$keep) == 0) next
    for (rule in c("majority", "plurality")) {

      cons <- rederive_consensus(report, sc$keep, rule)
      tc   <- table(cons$Tier)

      rows[[length(rows) + 1]] <- data.frame(
        Scenario        = sc$name,
        Pipelines_Kept  = paste(sc$keep, collapse = " + "),
        N_Pipelines     = length(sc$keep),
        Consensus_Rule  = rule,
        Tier_1          = as.integer(tc["Tier 1"] %|NA|% 0),
        Tier_2          = as.integer(tc["Tier 2"] %|NA|% 0),
        Tier_3          = as.integer(tc["Tier 3"] %|NA|% 0),
        Tier_4          = as.integer(tc["Tier 4"] %|NA|% 0),
        Pct_Assigned    = round(100 * mean(cons$Tier != "Tier 4"), 1),
        Pct_Tier1       = round(100 * mean(cons$Tier == "Tier 1"), 1),
        stringsAsFactors = FALSE
      )
    }
  }

  out <- bind_rows(rows)
  print(out %>% select(-Pipelines_Kept) %>% as.data.frame(), row.names = FALSE)
  out
}

# small helper: NA-safe default for table lookups
`%|NA|%` <- function(a, b) if (length(a) == 0 || is.na(a)) b else a


plot_sensitivity <- function(sens, out_dir) {

  long <- sens %>%
    select(Scenario, Consensus_Rule, Tier_1, Tier_2, Tier_3, Tier_4) %>%
    pivot_longer(starts_with("Tier_"), names_to = "Tier", values_to = "n") %>%
    mutate(Tier = gsub("_", " ", Tier))

  p <- ggplot(long, aes(x = Scenario, y = n, fill = Tier)) +
    geom_col(position = "fill") +
    facet_wrap(~Consensus_Rule, ncol = 1) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = c("Tier 1" = "#009E73", "Tier 2" = "#56B4E9",
                                 "Tier 3" = "#E69F00", "Tier 4" = "#D55E00")) +
    coord_flip() +
    theme_bw() +
    labs(title = "How much does the result depend on any one pipeline?",
         subtitle = "Tier composition after dropping each pipeline, under both consensus rules",
         x = "", y = "Share of samples")

  ggsave(file.path(out_dir, "Plot_Sensitivity_DropOnePipeline.pdf"), p, width = 10, height = 8)
}


# ==============================================================================
# SECTION 4: THE COHERENT BEST-VS-NEXT TRIO
# ==============================================================================
# The trio reported to economists is:
#
#   Best_Next_Gap          min  of Separation_<p>    (the least convinced agreer)
#   Next_Best_Label        mode of Next_<p>
#   Next_Best_Proportion   median of SecondShare_<p>
#
# computed from ONLY the pipelines that chose the consensus bin, so all three
# refer to the same assigned bin. NA where there is no consensus bin, which is
# honest rather than invented.
#
# That restriction is NOT implemented here. It lives in the pipeline, in
# summarise_consensus_geometry() (R/04_Classification_and_Synthesis.R, Section
# 3b), and the technical report already carries its output. This script simply
# calls the same function - which it must, rather than reading the report's
# columns, because dropping a pipeline RE-DERIVES the consensus, and geometry
# coherent with the full-pipeline consensus is not coherent with the new one.
#
# One definition, two callers. No statistical logic in this file.
# ==============================================================================

coherent_trio <- function(report, cons, keep) {

  geom <- summarise_consensus_geometry(report, keep, cons$Consensus_Label)

  # The technical report deliberately keeps a POOLED second-component share for
  # samples with no consensus bin, because the sample-state cascade uses it to
  # recognise complex mixtures. Here that would be unreadable: a "proportion
  # coming from the next-best bin" printed next to an empty next-best bin. So
  # the economist-facing view blanks it. This is a presentation rule, not a
  # second definition of the statistic.
  no_bin <- is.na(geom$Second_Component_Label)

  data.frame(
    Best_Next_Gap        = geom$Separation,
    Next_Best_Label      = geom$Second_Component_Label,
    Next_Best_Proportion = ifelse(no_bin, NA_real_, geom$Second_Component_Share),
    stringsAsFactors     = FALSE
  )
}


# ==============================================================================
# SECTION 5: REFERENCE TYPE AND BIN SUPPORT
# ==============================================================================

# --- Map each bin to a material type ---------------------------------------
# Preference order: the metadata's own type column (authoritative), then a
# prefix parse of the bin name as a fallback.
derive_reference_type <- function(lookup, metadata) {

  type_col <- intersect(c("X_type_original", "cross_type", "material_class"),
                        colnames(metadata))
  name_col <- NULL

  if (length(type_col) > 0) {
    type_col <- type_col[1]
    # Which metadata column actually holds the variety names in the lookup?
    for (cand in c("reference_original", "reference")) {
      if (cand %in% colnames(metadata) &&
          length(intersect(metadata[[cand]], lookup$reference_variety)) > 0) {
        name_col <- cand; break
      }
    }
  }

  prefix_type <- function(x) {
    ty <- rep("None", length(x))
    ty[grepl("^\\s*OPVxOPV", x, ignore.case = TRUE)] <- "OPVxOPV"
    ty[grepl("^\\s*OPV", x, ignore.case = TRUE) & ty == "None"] <- "OPV"
    ty[grepl("LOCAL", x, ignore.case = TRUE)] <- "LOCAL"
    ty[grepl("WH|HYBRID", x, ignore.case = TRUE)] <- "3WH"
    ty
  }

  if (is.null(name_col)) {
    cat("  - Reference type: no matching metadata column; using bin-name prefixes.\n")
    return(data.frame(
      representative_label = unique(lookup$representative_label),
      Consensus_Reference_Type = prefix_type(unique(lookup$representative_label)),
      stringsAsFactors = FALSE
    ))
  }

  cat(paste0("  - Reference type from metadata columns '", name_col, "' / '", type_col, "'.\n"))

  var_type <- metadata %>%
    select(variety = !!sym(name_col), ty = !!sym(type_col)) %>%
    filter(!is.na(variety), !is.na(ty)) %>%
    distinct()

  lookup %>%
    left_join(var_type, by = c("reference_variety" = "variety")) %>%
    group_by(representative_label) %>%
    summarise(
      Consensus_Reference_Type = {
        v <- ty[!is.na(ty)]
        if (length(v) == 0) prefix_type(representative_label[1]) else
          names(sort(table(v), decreasing = TRUE))[1]
      },
      .groups = "drop"
    )
}


# --- How many reference samples back each bin? ------------------------------
derive_bin_support <- function(signatures, lookup) {

  if (!is.null(signatures) && "N_Reference_Samples_In_Label" %in% colnames(signatures)) {
    return(signatures %>%
             group_by(representative_label) %>%
             summarise(N_Reference_Samples_Backing_Label =
                         suppressWarnings(max(N_Reference_Samples_In_Label, na.rm = TRUE)),
                       .groups = "drop") %>%
             mutate(N_Reference_Samples_Backing_Label =
                      ifelse(is.finite(N_Reference_Samples_Backing_Label),
                             as.integer(N_Reference_Samples_Backing_Label), NA_integer_)))
  }

  cat("  - Reference_Signatures.csv unavailable; counting named varieties per bin instead.\n")
  lookup %>%
    group_by(representative_label) %>%
    summarise(N_Reference_Samples_Backing_Label = NA_integer_, .groups = "drop")
}


# ==============================================================================
# SECTION 6: THE SLIM HANDOVER TABLE
# ==============================================================================

build_handover_table <- function(inputs, keep, rule, plain_names = TRUE) {

  cat("\n--- Building the handover table ---\n")

  report <- inputs$report

  cons  <- rederive_consensus(report, keep, rule)
  trio  <- coherent_trio(report, cons, keep)
  rtype <- derive_reference_type(inputs$lookup, inputs$metadata)
  supp  <- derive_bin_support(inputs$signatures, inputs$lookup)

  syn <- inputs$lookup %>%
    group_by(representative_label) %>%
    summarise(Consensus_Synonyms = paste(sort(unique(reference_variety)), collapse = " | "),
              .groups = "drop")

  out <- cons %>%
    select(Farmer_Sample_ID, Consensus_Label, Tier, Category, N_Pipelines_Agreeing) %>%
    left_join(rtype, by = c("Consensus_Label" = "representative_label")) %>%
    left_join(syn,   by = c("Consensus_Label" = "representative_label")) %>%
    left_join(supp,  by = c("Consensus_Label" = "representative_label")) %>%
    bind_cols(trio) %>%
    mutate(Consensus_Reference_Type = coalesce(Consensus_Reference_Type, "None"))

  # per-pipeline block, only for the pipelines actually kept
  for (p in keep) {
    out[[paste0("Label_", p)]] <- report[[paste0("Label_", p)]]
    out[[paste0("Score_", p)]] <- report[[paste0("Score_", p)]]
    out[[paste0("Pass_",  p)]] <- report[[paste0("Pass_",  p)]]
  }

  # sample-level quality
  for (cl in c("Adjusted_Ho", "Heterozygosity_Ho", "Call_Rate", "QC_Flag")) {
    out[[cl]] <- if (cl %in% colnames(report)) report[[cl]] else NA
  }

  out <- out %>%
    select(Farmer_Sample_ID, Consensus_Label, Consensus_Reference_Type, Consensus_Synonyms,
           Tier, Category, N_Pipelines_Agreeing,
           Best_Next_Gap, Next_Best_Label, Next_Best_Proportion,
           starts_with("Label_"), starts_with("Score_"), starts_with("Pass_"),
           Adjusted_Ho, Heterozygosity_Ho, Call_Rate, QC_Flag,
           N_Reference_Samples_Backing_Label)

  if (!plain_names) {
    out <- out %>% rename(
      Separation             = Best_Next_Gap,
      Second_Component_Label = Next_Best_Label,
      Second_Component_Share = Next_Best_Proportion
    )
  }

  cat(paste0("  - ", nrow(out), " samples x ", ncol(out), " columns",
             "  (technical report had ", ncol(report), ")\n"))
  print(table(out$Tier))

  out
}


# ==============================================================================
# SECTION 7: CODEBOOK
# ==============================================================================
# A 27-column file is only usable by a non-specialist if every column has a
# plain-English definition next to it. This is that file.
# ==============================================================================

build_codebook <- function(handover, keep, rule, plain_names) {

  nm <- function(plain, original) if (plain_names) plain else original

  fixed <- tribble(
    ~Column, ~Meaning, ~Type, ~Range_or_Levels, ~Caveat,

    "Farmer_Sample_ID",
    "Sample identifier. Join key to household data.",
    "text", "one row per sample",
    "Read as TEXT. read.csv() converts numeric-looking IDs to integers and destroys leading zeros.",

    "Consensus_Label",
    "The reference BIN the sample was assigned to. A bin is a group of named reference varieties that the marker panel cannot tell apart, reported under one representative name. 'None' means the pipelines did not reach agreement.",
    "text", "bin name, or 'None'",
    "A bin is not always a single variety - see Consensus_Synonyms.",

    "Consensus_Reference_Type",
    "Material type of the assigned bin: 3WH (three-way hybrid), OPV (open-pollinated variety), OPVxOPV, LOCAL, or None.",
    "categorical", "3WH / OPV / OPVxOPV / LOCAL / None",
    "Hybrids are generally resolvable by the panel and OPVs generally are not, so this variable partly measures the panel's resolving power rather than farmer behaviour. Interpret coefficients on it with care.",

    "Consensus_Synonyms",
    "The named reference varieties inside the assigned bin, pipe-separated. If several names appear, the panel cannot distinguish them and the assignment is to the group, not to one variety.",
    "text", "e.g. 'A | B | C'",
    "Empty when there is no consensus bin.",

    "Tier",
    "Confidence grouping. Tier 1 all pipelines agree on the bin; Tier 2 a majority agree; Tier 3 all agree the nearest bin is too distant to confirm (possible variety absent from the panel); Tier 4 no agreement.",
    "ordered categorical", "Tier 1 < Tier 2 < Tier 3 < Tier 4",
    "Tier is about METHOD AGREEMENT and threshold passing, not about sample quality or panel quality.",

    "Category",
    "The eight-level version of Tier. The '(Weak)' suffix marks the lower-confidence variant of the same outcome.",
    "ordered categorical",
    "Clear Match; Clear Match (Weak); Predominant Match; Predominant Match (Weak); Likely Novel; Likely Novel (Weak); Complex Mixture; Unassignable",
    "The suffix was '(Provisional)' in earlier versions of this pipeline and is now '(Weak)'. Any code matching the old strings must be updated.",

    "N_Pipelines_Agreeing",
    "How many of the retained pipelines chose the consensus bin as their own nearest bin.",
    "integer", "0 to the number of pipelines retained",
    "With an even number of pipelines a 2-2 split has no majority by arithmetic and falls to Tier 4. See the sensitivity table.",

    nm("Best_Next_Gap", "Separation"),
    "How much closer the sample is to its assigned bin than to the next-closest bin, expressed as a fraction of how far apart those two bins are. 0 means the sample is equidistant and the assignment is effectively a coin flip; 1 means it sits essentially on the assigned bin.",
    "numeric", "0 to 1",
    "Computed only from the pipelines that agreed on the consensus bin, and taken as the MINIMUM across them (the least convinced agreeing pipeline). Empty when there is no consensus bin.",

    nm("Next_Best_Label", "Second_Component_Label"),
    "The second-closest reference bin.",
    "text", "bin name",
    "The most commonly nominated runner-up among the pipelines that agreed on the consensus bin. Empty when there is no consensus bin.",

    nm("Next_Best_Proportion", "Second_Component_Share"),
    "If the sample were a mixture of the assigned bin and the next-best bin, this is the estimated fraction coming from the next-best one. 0 means pure assigned bin; 0.5 means an even blend.",
    "numeric", "0 to 1",
    "A geometric estimate from three distances, not a fitted admixture proportion. Treat as indicative. Empty when there is no consensus bin.",

    "Adjusted_Ho",
    "Within-sample allelic diversity: the probability that two randomly drawn alleles at a random marker differ. Higher means the sample contains more than one genotype - a mixture, a hybrid, or a segregating population.",
    "numeric", "0 to 0.5 (NOT 0 to 1)",
    "About half its variance is explained by sequencing coverage. ALWAYS include Call_Rate as a control when using it as an outcome or regressor.",

    "Heterozygosity_Ho",
    "Legacy measure: the fraction of markers called heterozygous under a fixed allele-fraction window at a minimum read depth.",
    "numeric", "0 to 1",
    "Depth-confounded: a true heterozygote at low coverage is often scored homozygous. Correlates 0.96 with Adjusted_Ho - NEVER put both in the same model. Retained only for continuity with earlier analyses.",

    "Call_Rate",
    "Fraction of retained markers with data for this sample. A coverage measure.",
    "numeric", "0 to 1",
    "Required control whenever a diversity measure is used.",

    "QC_Flag",
    "Technical quality: OK, or the reason the sample was flagged.",
    "categorical", "OK / LOW_CALL_RATE / LOW_DEPTH / TOO_FEW_LOCI",
    "A flagged sample can imitate both a complex mixture and a novel variety. Consider excluding non-OK samples.",

    "N_Reference_Samples_Backing_Label",
    "How many reference samples support the assigned bin.",
    "integer", ">= 1",
    "A value of 1 means the assignment rests on a single reference tube. Treat those calls as provisional."
  )

  per_pipeline <- bind_rows(lapply(keep, function(p) tribble(
    ~Column, ~Meaning, ~Type, ~Range_or_Levels, ~Caveat,

    paste0("Label_", p),
    paste0("The nearest reference BIN according to the ", p, " method, on its own."),
    "text", "bin name",
    "This is a bin, not an individual variety.",

    paste0("Score_", p),
    paste0("Genetic distance from the sample to that bin under ", p,
           ". Computed as the MEDIAN distance across all reference samples in the bin. Smaller is more similar."),
    "numeric", "method-specific scale",
    "Scales are NOT comparable between methods - do not compare a Nei score to an IBS score. This is a bin-level distance, not a distance to one reference tube.",

    paste0("Pass_", p),
    paste0("TRUE if Score_", p, " is within the distance threshold set for ", p, " in this run."),
    "logical", "TRUE / FALSE",
    "Thresholds differ per method and are recorded in the run-constants file."
  )))

  out <- bind_rows(fixed, per_pipeline)

  # Every emitted column must be documented; an undocumented column in a file
  # handed to a non-specialist is worse than no file.
  undocumented <- setdiff(colnames(handover), out$Column)
  if (length(undocumented) > 0) {
    stop("Codebook is missing entries for: ", paste(undocumented, collapse = ", "))
  }

  # keep the codebook in the same order as the data file
  out <- out[match(colnames(handover), out$Column), ]
  out$Position <- seq_len(nrow(out))

  out %>% select(Position, Column, Meaning, Type, Range_or_Levels, Caveat)
}


build_run_constants <- function(inputs, keep, rule, handover) {

  report <- inputs$report

  rows <- list(
    data.frame(Item = "Pipelines retained", Value = paste(keep, collapse = " + ")),
    data.frame(Item = "Pipelines available in the technical report",
               Value = paste(detect_pipelines(report), collapse = " + ")),
    data.frame(Item = "Consensus rule", Value = rule),
    data.frame(Item = "Samples", Value = as.character(nrow(handover))),
    data.frame(Item = "Columns", Value = as.character(ncol(handover))),
    data.frame(Item = "Technical report columns", Value = as.character(ncol(report))),
    data.frame(Item = "Pipeline version", Value = PIPELINE_VERSION),
    data.frame(Item = "Prepared", Value = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  )

  for (p in detect_pipelines(report)) {
    tc <- paste0("Threshold_", p)
    sc <- paste0("ThresholdSrc_", p)
    if (tc %in% colnames(report)) {
      rows[[length(rows) + 1]] <- data.frame(
        Item  = paste0("Threshold applied: ", p),
        Value = paste0(signif(suppressWarnings(stats::median(report[[tc]], na.rm = TRUE)), 6),
                       if (sc %in% colnames(report))
                         paste0("  (source: ", names(sort(table(report[[sc]]), decreasing = TRUE))[1], ")")
                       else "")
      )
    }
  }

  bind_rows(rows)
}


# ==============================================================================
# SECTION 8: THRESHOLD SELECTION DIAGNOSTIC
# ==============================================================================
# Farmer distributions for every pipeline, reference distributions overlaid
# wherever a reference matrix existed (internal pipelines only), and the
# candidate thresholds marked.
#
# SCALE NOTE. All candidates are recomputed here on the BIN-LEVEL scale, which
# is the scale the classifier actually thresholds. In script 02, the "median" and
# "permissive" keywords are derived from the 1-NN score (distance to the nearest
# reference SAMPLE) while the 5% FNR value is derived from the bin-level score -
# so those two families are not directly comparable in Threshold_Suggestions.csv.
# Recomputing them here puts every line on one axis.
# ==============================================================================

find_antimode <- function(x, lo = 0.15, hi = 0.85) {
  x <- x[is.finite(x)]
  if (length(x) < 30) return(NA_real_)
  d <- stats::density(x)
  rng <- stats::quantile(x, c(lo, hi), na.rm = TRUE, names = FALSE)
  keep <- d$x >= rng[1] & d$x <= rng[2]
  if (sum(keep) < 5) return(NA_real_)
  d$x[keep][which.min(d$y[keep])]
}


plot_threshold_selection <- function(inputs, keep, out_dir, percentile = 0.95) {

  cat("\n--- Threshold selection diagnostic ---\n")

  report <- inputs$report
  loo    <- inputs$loo
  all_p  <- detect_pipelines(report)

  farmer <- bind_rows(lapply(all_p, function(p) {
    data.frame(Pipeline = p,
               Score = suppressWarnings(as.numeric(report[[paste0("Score_", p)]])),
               stringsAsFactors = FALSE)
  })) %>% filter(is.finite(Score))

  refdist <- NULL
  if (!is.null(loo) && all(c("Pipeline", "Label_Best_Score") %in% colnames(loo))) {
    refdist <- loo %>%
      filter(if ("Testable" %in% colnames(loo)) Testable else TRUE) %>%
      transmute(Pipeline, Score = suppressWarnings(as.numeric(Label_Best_Score))) %>%
      filter(is.finite(Score))
  }

  # --- candidate thresholds, all on the bin-level scale --------------------
  cand <- list()

  for (p in all_p) {

    applied <- if (paste0("Threshold_", p) %in% colnames(report))
      suppressWarnings(stats::median(report[[paste0("Threshold_", p)]], na.rm = TRUE)) else NA_real_

    med <- NA_real_; pct <- NA_real_; fnr <- NA_real_

    if (!is.null(loo)) {
      lp <- loo %>% filter(Pipeline == p)
      if ("Testable" %in% colnames(lp)) lp <- lp %>% filter(Testable)

      if (nrow(lp) > 5 && "Label_Best_Score" %in% colnames(lp)) {
        per_var <- lp %>%
          group_by(True_Variety) %>%
          summarise(m = median(as.numeric(Label_Best_Score), na.rm = TRUE), .groups = "drop")
        med <- median(per_var$m, na.rm = TRUE)
        pct <- quantile(per_var$m, percentile, na.rm = TRUE, names = FALSE)

        if ("Correct_Label_Level" %in% colnames(lp)) {
          ok <- as.numeric(lp$Label_Best_Score[as.logical(lp$Correct_Label_Level)])
          ok <- ok[is.finite(ok)]
          if (length(ok) > 5) fnr <- as.numeric(quantile(ok, 0.95, na.rm = TRUE, names = FALSE))
        }
      }
    }

    anti <- find_antimode(farmer$Score[farmer$Pipeline == p])

    cand[[p]] <- data.frame(
      Pipeline = p,
      Threshold = c(med, pct, fnr, anti, applied),
      Candidate = c("Median (reference)",
                    paste0(round(100 * percentile), "th pct across varieties (reference)"),
                    "5% FNR (reference LOO)",
                    "Farmer antimode (farmer based)",
                    "Applied in this run"),
      stringsAsFactors = FALSE
    )
  }

  cand <- bind_rows(cand) %>% filter(is.finite(Threshold))

  cand$Candidate <- factor(cand$Candidate, levels = c(
    "Median (reference)",
    paste0(round(100 * percentile), "th pct across varieties (reference)"),
    "5% FNR (reference LOO)",
    "Farmer antimode (farmer based)",
    "Applied in this run"))

  cols <- setNames(
    c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "black"),
    levels(cand$Candidate))

  p_thr <- ggplot() +
    geom_density(data = farmer, aes(x = Score, fill = "Farmer samples"),
                 colour = "grey30", alpha = 0.55)

  if (!is.null(refdist) && nrow(refdist) > 0) {
    p_thr <- p_thr +
      geom_density(data = refdist, aes(x = Score, fill = "Reference (leave-one-out)"),
                   colour = "#0072B2", alpha = 0.30, linetype = "solid")
  }

  p_thr <- p_thr +
    geom_vline(data = cand, aes(xintercept = Threshold, colour = Candidate),
               linetype = "dashed", linewidth = 0.9) +
    facet_wrap(~Pipeline, scales = "free", ncol = 2) +
    scale_fill_manual(name = "Distribution",
                      values = c("Farmer samples" = "grey70",
                                 "Reference (leave-one-out)" = "#56B4E9")) +
    scale_colour_manual(name = "Candidate threshold", values = cols) +
    theme_bw() +
    theme(legend.position = "bottom", legend.box = "vertical") +
    labs(
      title = "Threshold selection: farmer distances against reference baselines",
      subtitle = paste0("All values on the bin-level scale the classifier uses. ",
                        "Reference overlay appears only where a reference matrix exists."),
      x = "Distance to nearest reference bin", y = "Density"
    )

  ggsave(file.path(out_dir, "Plot_Threshold_Selection.pdf"), p_thr, width = 12, height = 8)
  write.csv(cand, file.path(out_dir, "Threshold_Candidates.csv"), row.names = FALSE)

  cat(paste0("  - ", nrow(cand), " candidate thresholds across ",
             dplyr::n_distinct(cand$Pipeline), " pipelines.\n"))

  cand
}


# ==============================================================================
# SECTION 9: RELATIONSHIPS AMONG THE RETAINED VARIABLES
# ==============================================================================

analyse_relationships <- function(handover, keep, out_dir) {

  cat("\n--- Relationships among retained variables ---\n")

  num_cols <- c(paste0("Score_", keep),
                "Best_Next_Gap", "Separation",
                "Next_Best_Proportion", "Second_Component_Share",
                "Adjusted_Ho", "Heterozygosity_Ho",
                "Call_Rate", "N_Reference_Samples_Backing_Label")
  num_cols <- intersect(num_cols, colnames(handover))
  num_cols <- num_cols[vapply(handover[num_cols], function(x) sum(is.finite(x)) > 10, logical(1))]

  # --- A. Spearman correlation matrix -----------------------------------
  cm <- suppressWarnings(cor(handover[num_cols], method = "spearman", use = "pairwise.complete.obs"))
  write.csv(round(cm, 3), file.path(out_dir, "Relationships_Correlation.csv"))

  cm_long <- reshape2::melt(cm, varnames = c("x", "y"), value.name = "rho")

  p_cor <- ggplot(cm_long, aes(x = x, y = y, fill = rho)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6) +
    scale_fill_gradient2(low = "#D55E00", mid = "#F0E442", high = "#0072B2",
                         midpoint = 0, limits = c(-1, 1), name = "Spearman") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Correlations among the retained variables",
         subtitle = "Pairs above |0.9| should not enter the same model",
         x = "", y = "")

  ggsave(file.path(out_dir, "Plot_Relationships_Correlation.pdf"), p_cor,
         width = 9, height = 8)

  # --- B. Per-tier summary, with effect size ----------------------------
  rows <- list()
  for (v in num_cols) {
    sub <- handover[is.finite(handover[[v]]), c(v, "Tier", "Consensus_Reference_Type")]
    if (nrow(sub) < 8 || dplyr::n_distinct(sub$Tier) < 2) next

    kt <- suppressWarnings(stats::kruskal.test(sub[[v]] ~ factor(sub$Tier)))
    k  <- dplyr::n_distinct(sub$Tier)
    eps2 <- max((as.numeric(kt$statistic) - k + 1) / (nrow(sub) - k), 0)

    med <- tapply(sub[[v]], sub$Tier, median, na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(
      Variable = v, N = nrow(sub),
      as.data.frame(t(round(med, 4))),
      Epsilon_Squared_vs_Tier = round(eps2, 3),
      P_Value = signif(kt$p.value, 3),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }
  # With very few samples or a single tier present, nothing is testable - emit an
  # empty, correctly-shaped file rather than failing.
  summ <- if (length(rows) == 0) {
    data.frame(Variable = character(0), N = integer(0),
               Epsilon_Squared_vs_Tier = numeric(0), P_Value = numeric(0))
  } else {
    bind_rows(rows) %>% arrange(desc(Epsilon_Squared_vs_Tier))
  }

  write.csv(summ, file.path(out_dir, "Relationships_By_Tier.csv"), row.names = FALSE)
  if (nrow(summ) == 0) {
    cat("  - too few samples or only one tier present; per-tier ranking skipped.\n")
  } else {
    cat("  - variables ranked by how strongly they separate the tiers:\n")
    print(as.data.frame(summ), row.names = FALSE)
  }

  # --- C. CDF by tier (mirrors the economists' existing figures) --------
  key <- intersect(c("Adjusted_Ho", "Heterozygosity_Ho",
                     "Best_Next_Gap", "Separation",
                     "Next_Best_Proportion", "Second_Component_Share",
                     paste0("Score_", keep)), num_cols)

  cdf_dat <- handover %>%
    select(Tier, all_of(key)) %>%
    pivot_longer(-Tier, names_to = "Variable", values_to = "Value") %>%
    filter(is.finite(Value))

  p_cdf <- ggplot(cdf_dat, aes(x = Value, colour = Tier)) +
    stat_ecdf(linewidth = 0.8) +
    facet_wrap(~Variable, scales = "free_x") +
    scale_colour_manual(values = c("Tier 1" = "#009E73", "Tier 2" = "#56B4E9",
                                   "Tier 3" = "#E69F00", "Tier 4" = "#D55E00")) +
    theme_bw() + theme(legend.position = "bottom") +
    labs(title = "Cumulative distributions by match tier",
         x = "", y = "Cumulative probability")

  ggsave(file.path(out_dir, "Plot_Relationships_CDF_By_Tier.pdf"), p_cdf,
         width = 12, height = 8)

  # --- D. Score-pair scatter matrix, coloured by tier -------------------
  sc <- paste0("Score_", keep)
  if (length(sc) >= 2) {
    prs <- combn(sc, 2, simplify = FALSE)
    pair_dat <- bind_rows(lapply(prs, function(pp) {
      data.frame(
        xvar = pp[1], yvar = pp[2],
        x = suppressWarnings(as.numeric(handover[[pp[1]]])),
        y = suppressWarnings(as.numeric(handover[[pp[2]]])),
        Tier = handover$Tier, stringsAsFactors = FALSE)
    })) %>% filter(is.finite(x), is.finite(y)) %>%
      mutate(panel = paste(sub("^Score_", "", yvar), "vs", sub("^Score_", "", xvar)))

    p_pair <- ggplot(pair_dat, aes(x = x, y = y, colour = Tier)) +
      geom_point(alpha = 0.55, size = 1.1) +
      facet_wrap(~panel, scales = "free") +
      scale_colour_manual(values = c("Tier 1" = "#009E73", "Tier 2" = "#56B4E9",
                                     "Tier 3" = "#E69F00", "Tier 4" = "#D55E00")) +
      theme_bw() + theme(legend.position = "bottom") +
      labs(title = "Score relationships between methods, by tier",
           x = "", y = "")

    ggsave(file.path(out_dir, "Plot_Relationships_Score_Pairs.pdf"), p_pair,
           width = 12, height = 9)
  }

  # --- E. Crosstabs -----------------------------------------------------
  ct1 <- as.data.frame.matrix(table(handover$Tier, handover$Consensus_Reference_Type))
  ct1$Tier <- rownames(ct1)
  write.csv(ct1, file.path(out_dir, "Relationships_Tier_by_ReferenceType.csv"), row.names = FALSE)

  ct2 <- as.data.frame.matrix(table(handover$Tier, handover$QC_Flag))
  ct2$Tier <- rownames(ct2)
  write.csv(ct2, file.path(out_dir, "Relationships_Tier_by_QCFlag.csv"), row.names = FALSE)

  cat("\n  Tier x reference type:\n")
  print(table(handover$Tier, handover$Consensus_Reference_Type))

  invisible(summ)
}


# ==============================================================================
# SECTION 10: DENDROGRAMS FOR THE RE-DERIVED TIERS
# ==============================================================================
# Reuses the pipeline's own generate_diagnostic_dendrogram(), so the trees look
# and behave exactly as the ones script 04 produces - only the tier membership
# differs, reflecting the pipelines retained here.
# ==============================================================================

make_tier_dendrograms <- function(inputs, handover, keep, config, out_dir, tag) {

  counts_file <- file.path(inputs$dirs$d1, "filtered_raw_counts.csv")
  if (!file.exists(counts_file)) {
    cat("\n  - Skipping dendrograms (filtered_raw_counts.csv not found).\n")
    return(invisible(NULL))
  }

  cat("\n--- Dendrograms for the re-derived tiers ---\n")
  raw_counts <- read_csv_ids_as_character(counts_file, check.names = FALSE)

  # generate_diagnostic_dendrogram() reads Category, Consensus_Label and
  # Label_<p> off the table it is given.
  master <- handover
  if (!"Consensus_Label" %in% colnames(master)) return(invisible(NULL))

  for (tier_val in c("Tier 1", "Tier 2", "Tier 3", "Tier 4")) {

    ids <- master$Farmer_Sample_ID[master$Tier == tier_val]
    if (length(ids) == 0) next

    fname <- paste0("Dendrogram_", gsub(" ", "_", tier_val), "_", tag, ".pdf")

    ok <- try(generate_diagnostic_dendrogram(
      sample_ids   = ids,
      raw_counts   = raw_counts,
      master_table = master,
      metadata_df  = inputs$metadata,
      lookup_df    = inputs$lookup,
      output_file  = file.path(out_dir, fname),
      pipelines    = keep,
      config       = config
    ), silent = TRUE)

    if (inherits(ok, "try-error")) {
      cat(paste0("  - ", tier_val, ": dendrogram failed (", conditionMessage(attr(ok, "condition")), ")\n"))
    }
  }
}


# ==============================================================================
# SECTION 11: MAIN ENTRY POINT
# ==============================================================================

run_handover_preprocessing <- function(config          = NULL,
                                      keep_pipelines   = NULL,
                                      drop_pipelines   = NULL,
                                      consensus_rule   = "majority",
                                      out_subdir       = "05_Handover_Output",
                                      plain_names      = TRUE,
                                      make_dendrograms = TRUE,
                                      scenarios_only   = FALSE,
                                      allow_orphans    = FALSE,
                                      percentile       = 0.95) {

  if (is.null(config)) {
    if (!require("yaml")) install.packages("yaml")
    config <- yaml::read_yaml("config.yml")
  }

  out_dir <- file.path(config$output_dir, out_subdir)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  cat("========================================================\n")
  cat("--- HANDOVER PREPROCESSING (read-only) ---\n")
  cat("========================================================\n\n")

  inputs <- load_handover_inputs(config)
  all_p  <- detect_pipelines(inputs$report)
  cat(paste0("  - pipelines found: ", paste(all_p, collapse = ", "), "\n"))

  # 1. sensitivity table, always produced
  sens <- build_sensitivity_table(inputs$report, all_p)
  write.csv(sens, file.path(out_dir, "Sensitivity_DropOnePipeline.csv"), row.names = FALSE)
  plot_sensitivity(sens, out_dir)

  if (scenarios_only) {
    cat("\n  scenarios_only = TRUE: stopping after the sensitivity table.\n")
    cat("\n--- HANDOVER PREPROCESSING COMPLETE ---\n")
    return(invisible(list(sensitivity = sens)))
  }

  # 2. which pipelines to retain
  keep <- if (!is.null(keep_pipelines)) {
    intersect(keep_pipelines, all_p)
  } else if (!is.null(drop_pipelines)) {
    setdiff(all_p, drop_pipelines)
  } else {
    all_p
  }
  if (length(keep) == 0) stop("No pipelines left to retain.")

  cat(paste0("\n  - retaining: ", paste(keep, collapse = " + "),
             "   | consensus rule: ", consensus_rule, "\n"))

  # 3. integrity
  check_handover_integrity(inputs, allow_orphans = allow_orphans)

  # 4. the slim table, codebook, run constants
  handover <- build_handover_table(inputs, keep, consensus_rule, plain_names)

  tag <- paste0(length(keep), "pipelines_", consensus_rule)

  write.csv(handover, file.path(out_dir, "Variety_Assignment_ForAnalysis.csv"), row.names = FALSE)

  codebook <- build_codebook(handover, keep, consensus_rule, plain_names)
  write.csv(codebook, file.path(out_dir, "Variety_Assignment_Codebook.csv"), row.names = FALSE)

  constants <- build_run_constants(inputs, keep, consensus_rule, handover)
  write.csv(constants, file.path(out_dir, "Variety_Assignment_RunConstants.csv"), row.names = FALSE)

  # 5. diagnostics
  plot_threshold_selection(inputs, keep, out_dir, percentile = percentile)
  analyse_relationships(handover, keep, out_dir)

  if (make_dendrograms) {
    make_tier_dendrograms(inputs, handover, keep, config, out_dir, tag)
  }

  cat(paste0("\n--- Files written to ", out_dir, " ---\n"))
  for (f in sort(list.files(out_dir))) cat(paste0("    ", f, "\n"))

  cat("\n--- HANDOVER PREPROCESSING COMPLETE ---\n")

  invisible(list(sensitivity = sens, handover = handover,
                 codebook = codebook, constants = constants))
}


# ==============================================================================
# MANUAL RUN
# ==============================================================================
if (FALSE) {
  source("handover_preprocessing.R")

  # 1. look at the scenarios first
  #run_handover_preprocessing(scenarios_only = TRUE)

  # 2. then produce the handover, keeping whichever pipelines you want
  #run_handover_preprocessing(drop_pipelines = "IBS")
  run_handover_preprocessing()
}
