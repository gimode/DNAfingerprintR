# ==============================================================================
# Title:       New project
# Author:      Davis Gimode
# Description: This script creates a project folder with data/ and output/
#              subfolders and a config.yml copied from the template.
#
# Usage:
#   source("C:/tools/consensus_pipeline/tools/new_project.R")
#   new_project("D:/projects/maize_ss")
#
# Put your input files in data/, edit config.yml, then run the pipeline from
# the project folder (see docs/HOWTO.md).
# ==============================================================================

# Find the pipeline folder from the location of this script
PIPELINE_DIR <- local({
  this_file <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) { this_file <- f; break }
  }
  if (is.null(this_file)) {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(arg) > 0) this_file <- sub("^--file=", "", arg[1])
  }
  if (is.null(this_file)) {
    if (exists("PIPELINE_DIR", envir = globalenv())) return(get("PIPELINE_DIR", envir = globalenv()))
    here <- getwd()
  } else {
    here <- dirname(normalizePath(this_file))
  }
  if (dir.exists(file.path(here, "R"))) here else dirname(here)
})


# Create the project folder. An existing config.yml is never overwritten.
new_project <- function(path) {

  dir.create(file.path(path, "data"),   recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(path, "output"), recursive = TRUE, showWarnings = FALSE)

  config_path <- file.path(path, "config.yml")
  if (file.exists(config_path)) {
    message("config.yml already exists in ", path, "; left unchanged.")
  } else {
    file.copy(file.path(PIPELINE_DIR, "config_template.yml"), config_path)
    message("Created ", config_path)
  }

  message("Project folder ready: ", normalizePath(path))
  message("Next: put your files in data/, edit config.yml, then")
  message('  setwd("', normalizePath(path, winslash = "/"), '")')
  message('  source("', file.path(normalizePath(PIPELINE_DIR, winslash = "/"), "Run_pipeline.R"), '")')
  invisible(normalizePath(path))
}
