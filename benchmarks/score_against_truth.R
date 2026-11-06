# ==============================================================================
# Title:       Score against truth
# Author:      Davis Gimode
# Description: This script scores a synthetic benchmark run against the truth table.
# ==============================================================================
#
#   Rscript benchmarks/score_against_truth.R <output_dir> [truth.csv]
#
# A call counts as correct when the consensus label is one of the accepted
# labels for that sample (synonyms are interchangeable; for a mixture the
# accepted label is the major component). A novel sample is correct when it is
# left unassigned or categorised as novel.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript benchmarks/score_against_truth.R <output_dir> [truth.csv]")
}
out_dir    <- args[1]
truth_file <- if (length(args) >= 2) args[2] else
  file.path("benchmarks", "synthetic", "synthetic_truth.csv")

truth  <- read.csv(truth_file, colClasses = "character")
report <- read.csv(file.path(out_dir, "04_Classification_Output",
                             "Final_Comprehensive_Report.csv"),
                   colClasses = "character", check.names = FALSE)

farm <- truth[truth$sample_role == "farmer", ]
farm <- merge(farm, report[, c("Farmer_Sample_ID", "Consensus_Label", "Tier", "Category")],
              by.x = "short_name", by.y = "Farmer_Sample_ID", all.x = TRUE)

farm$reported <- !is.na(farm$Consensus_Label)

farm$correct <- mapply(function(scen, accepted, label, category) {
  if (is.na(label)) return(FALSE)
  if (scen == "novel") {
    return(label %in% c("None", "Unassigned") || grepl("Novel", category))
  }
  label %in% strsplit(accepted, "|", fixed = TRUE)[[1]]
}, farm$scenario, farm$accepted_labels, farm$Consensus_Label, farm$Category)

summary_tab <- do.call(rbind, lapply(split(farm, farm$scenario), function(d) {
  data.frame(scenario = d$scenario[1],
             samples  = nrow(d),
             reported = sum(d$reported),
             correct  = sum(d$correct),
             pct_correct_of_reported = if (any(d$reported))
               round(100 * sum(d$correct) / sum(d$reported), 1) else NA)
}))
rownames(summary_tab) <- NULL

cat("\nAssignment accuracy by scenario\n")
print(summary_tab, row.names = FALSE)

cat("\nCategory by scenario\n")
print(table(scenario = farm$scenario, category = farm$Category, useNA = "ifany"))

write.csv(summary_tab, file.path(out_dir, "truth_score_summary.csv"), row.names = FALSE)
