# ==============================================================================
# Title:       Projects and example data
# Author:      Davis Gimode
# Description: This script holds new_project(), which sets up a project folder,
#              and example_data(), which locates the bundled synthetic panel.
# ==============================================================================


#' Create a project folder
#'
#' Creates a folder for one study with `data/`, `output/`, a `config.yml`
#' copied from the template, an RStudio project file and a `run_analysis.R`
#' script with the steps. Existing files are never overwritten.
#'
#' With `example = TRUE`, the synthetic example panel is copied into `data/`
#' and `config.yml` is set up to run it, so the whole pipeline can be tried
#' before using real data.
#'
#' @param path Folder to create. A relative path is created inside the working
#'   directory.
#' @param example Copy the example data and a matching config into the project.
#' @return Invisibly, the full path of the project folder.
#' @export
new_project <- function(path, example = FALSE) {

  dir.create(file.path(path, "data"),   recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(path, "output"), recursive = TRUE, showWarnings = FALSE)
  path <- normalizePath(path, winslash = "/")
  name <- basename(path)

  template <- function(file) {
    f <- system.file("templates", file, package = "DNAfingerprintR")
    if (!nzchar(f)) stop("Template '", file, "' is missing from the installed package.", call. = FALSE)
    f
  }

  write_once <- function(dest, lines) {
    if (file.exists(dest)) {
      message("  kept existing ", basename(dest))
    } else {
      writeLines(lines, dest)
      message("  created ", basename(dest))
    }
  }

  config_lines <- readLines(template("config_template.yml"))
  if (example) config_lines <- example_config(config_lines)

  write_once(file.path(path, "config.yml"), config_lines)
  write_once(file.path(path, paste0(name, ".Rproj")), readLines(template("project.Rproj")))
  write_once(file.path(path, "run_analysis.R"), readLines(template("run_analysis.R")))

  if (example) {
    files <- list.files(example_data(), full.names = TRUE)
    copied <- file.copy(files, file.path(path, "data"), overwrite = FALSE)
    message("  copied ", sum(copied), " example files to data/")
  }

  message("Project folder ready: ", path)
  message("Open ", name, ".Rproj in RStudio, then follow run_analysis.R.")
  invisible(path)
}


#' Folder holding the example data
#'
#' The example is a simulated panel of 245 samples on 2,000 markers: 25
#' reference varieties (inbreds, hybrids and OPVs), farmer samples that match a
#' reference, varieties missing from the reference set, two-variety mixtures,
#' and low-quality and failed samples. `synthetic_truth.csv` records what each
#' sample really is.
#'
#' Files: `synthetic_counts.csv` (DArT counts), `synthetic_numeric_standard.csv`
#' (0/1/2 calls from the same reads), `synthetic_metadata.csv` (also a template
#' for the metadata layout), `external_SYN_EXT.csv` (distances from an
#' independent marker set) and `synthetic_truth.csv`.
#'
#' @param file Optional file name within the folder.
#' @return Path to the folder, or to `file` within it.
#' @export
#' @examples
#' list.files(example_data())
#' head(read.csv(example_data("synthetic_metadata.csv")))
example_data <- function(file = NULL) {
  dir <- system.file("extdata", "example", package = "DNAfingerprintR")
  if (is.null(file)) dir else file.path(dir, file)
}


# Adapt the template config to the example data
example_config <- function(lines) {
  swap <- function(lines, from, to) {
    hit <- which(trimws(lines) == from)
    if (length(hit) != 1) stop("Template line not found: ", from)
    lines[hit] <- sub(trimws(from), to, lines[hit], fixed = TRUE)
    lines
  }
  lines <- swap(lines, 'metadata_file: "data/metadata.csv"', 'metadata_file: "data/synthetic_metadata.csv"')
  lines <- swap(lines, 'input_file:    "data/counts.csv"',  'input_file:    "data/synthetic_counts.csv"')
  lines <- swap(lines, 'pipelines: ["Nei", "Allele_Fraction", "IBS"]',
                'pipelines: ["Nei", "Allele_Fraction", "IBS", "SYN_EXT"]')
  lines <- swap(lines, '# trusted_sources: ["Seed company"]', 'trusted_sources: ["Seed company"]')
  lines <- swap(lines, '# similar_families:', 'similar_families:')
  lines <- swap(lines, '#   - ["VARIETY_A", "VARIETY_A_PRIME"]',
                '  - ["INB01", "INB01B"]\n    - ["HYB01", "HYB01B"]')
  c("# Example project: synthetic panel shipped with the package.",
    "# Suggested thresholds (1% null false-positive rate) once the run pauses:",
    "#   Nei: 0.06572, Allele_Fraction: 0.13621, IBS: 0.1191, SYN_EXT: 0.10432",
    "", lines)
}
