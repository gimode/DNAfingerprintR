# ==============================================================================
# Title:       Package imports
# Author:      Davis Gimode
# Description: This script declares the functions the pipeline uses from other
#              packages.
# ==============================================================================

#' DNAfingerprintR: consensus variety identification of field samples from SNP data
#'
#' Compares farmer or market samples with a reference panel of known
#' varieties using several distance methods, and combines them into a
#' consensus call. Start with [new_project()], then [run_pipeline()]; see the
#' user guide (`vignette("DNAfingerprintR")`) for a full walk-through.
#'
#' @keywords internal
#' @importFrom dplyr all_of arrange bind_cols bind_rows case_when coalesce count
#'   desc distinct filter first group_by left_join mutate n pull rename
#'   row_number select slice_max starts_with summarise sym transmute tribble
#'   ungroup
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom tibble rownames_to_column
#' @importFrom rlang :=
#' @importFrom ggplot2 aes coord_cartesian coord_flip element_text expansion
#'   facet_wrap geom_abline geom_bar geom_boxplot geom_col geom_density
#'   geom_histogram geom_hline geom_line geom_point geom_text geom_tile
#'   geom_violin geom_vline ggplot ggsave labs scale_color_manual
#'   scale_colour_manual scale_fill_brewer scale_fill_gradient2
#'   scale_fill_manual scale_size_continuous scale_y_continuous stat_ecdf theme
#'   theme_bw
#' @importFrom dendextend %>% assign_values_to_leaves_nodePar cutree labels<- set
#' @importFrom SNPRelate snpgdsClose snpgdsCreateGeno snpgdsIBS snpgdsOpen
#' @importFrom snpReady raw.data
#' @importFrom stats IQR as.dendrogram as.dist cor density hclust mad median
#'   na.omit quantile sd setNames
#' @importFrom utils combn read.csv write.csv
#' @importFrom grDevices colorRampPalette dev.off pdf rgb
#' @importFrom graphics abline legend lines par plot polygon
"_PACKAGE"


# Column names used inside dplyr and ggplot2 calls
utils::globalVariables(c(
  "Adjusted_Ho",
  "After_QC",
  "Assigned_Representative_Label",
  "Before_QC",
  "Best_Match_Score",
  "Best_Match_Variety",
  "Best_Next_Gap",
  "Breeder_Decision",
  "Call_Rate",
  "Candidate",
  "Category",
  "Caveat",
  "Column",
  "Confidence",
  "Consensus_Bin_Size",
  "Consensus_Label",
  "Consensus_Reference_Type",
  "Consensus_Rule",
  "Consensus_Synonyms",
  "Correct_Label_Level",
  "Count",
  "Distance",
  "Diversity_IQR_Ref",
  "Diversity_Max_Ref",
  "Diversity_Min_Ref",
  "Entity",
  "Epsilon_Squared_vs_Tier",
  "Expected_Diversity_Ref",
  "FNR",
  "FPR",
  "Farmer_Sample_ID",
  "Heterozygosity_Ho",
  "Label_Best",
  "Label_Best_Score",
  "Meaning",
  "N_Correct",
  "N_Incorrect",
  "N_Pipelines_Agreeing",
  "N_Reference_Samples_Backing_Label",
  "N_Reference_Samples_In_Label",
  "N_Remaining",
  "N_Removed_Here",
  "N_Reps",
  "N_Samples",
  "Next_Best_Label",
  "Next_Best_Proportion",
  "Permissive_Threshold_Percentile",
  "Pipe",
  "Pipeline",
  "Pipelines_Kept",
  "Pipes",
  "Proposal_Type",
  "QC_Flag",
  "R_consensus",
  "Range_or_Levels",
  "Rate",
  "Ref_Distinctiveness",
  "Reference_Quality_Class",
  "Representative_Label",
  "Sample_ID",
  "Sample_State",
  "Scenario",
  "Score",
  "Separation",
  "Stage",
  "Status",
  "Synonyms",
  "Testable",
  "Threshold",
  "Threshold_Best_Youden",
  "Threshold_at_5pct_FNR",
  "Tier",
  "Tier_1",
  "Tier_2",
  "Tier_3",
  "Tier_4",
  "True_Label",
  "True_Variety",
  "Type",
  "Typical_Threshold_Median",
  "UCL_source",
  "Value",
  "Var",
  "Verdict",
  "Youden",
  "base_spread",
  "best",
  "between_p10",
  "bin_a",
  "bin_b",
  "c1",
  "c2",
  "candidate_synonym",
  "cap_value",
  "cluster_id",
  "cluster_id1",
  "cluster_id2",
  "comparison_type",
  "distance",
  "floor_val",
  "focal",
  "interleaving_score",
  "m",
  "material_class",
  "mean_dist_to_representative",
  "median_dist_to_representative",
  "median_score",
  "min_dist_to_nearest_group",
  "n_pairs",
  "n_samp",
  "n_samples_synonym",
  "n_tip_runs",
  "other",
  "own_bin",
  "pair_mean",
  "pair_median",
  "pair_min",
  "proposed_representative",
  "ratio",
  "reference",
  "reference1",
  "reference2",
  "reference_variety",
  "rep_label1",
  "rep_label2",
  "representative_label",
  "rho",
  "runs_excluding_bin",
  "s1",
  "s2",
  "sample1",
  "sample2",
  "short_name",
  "short_name_reference",
  "short_name_sample",
  "shrink_weight",
  "shrunk_spread",
  "spread_ratio",
  "synonym_variety",
  "threshold_variety",
  "ty",
  "v1",
  "v2",
  "variety",
  "variety_q90",
  "within_label_q90",
  "within_median",
  "within_q90",
  "within_variety_q90",
  "x",
  "xvar",
  "y",
  "yvar"
))
