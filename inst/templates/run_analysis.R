# ==============================================================================
# Title:       Run analysis
# Description: Steps for this project. Open the project's .Rproj file first, so
#              the working directory is this folder, then run the lines below
#              one block at a time. See the user guide for details.
# ==============================================================================

library(consensuspipeline)

# 1. Curate the reference panel (config.yml: run_mode: "curation_only") --------
run_pipeline()

# 2. Score farmer samples (config.yml: run_mode: "full") -----------------------
#    The first run pauses for thresholds. Review
#    output/03_Score_Calculation_Output/Threshold_Decision_Table.csv, enter the
#    values under 'thresholds:' in config.yml, then run again.
run_pipeline()

# 3. Handover table ------------------------------------------------------------
run_handover()

# Optional tools ---------------------------------------------------------------
# explore_reference_dendrogram()     # synonym proposals per material class
# posthoc_thresholds()               # rebuild the threshold table for a run
