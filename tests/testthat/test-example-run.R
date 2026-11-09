# Full run on the example data. Calls must match the stored reference run.

test_that("the example panel runs end to end and gives the expected calls", {
  skip_on_cran()
  p <- file.path(tempdir(), "example_run")
  unlink(p, recursive = TRUE)
  suppressMessages(new_project(p, example = TRUE))

  cfg <- yaml::read_yaml(file.path(p, "config.yml"))
  cfg$run_mode <- "full"
  cfg$curation$n_bootstrap <- 0
  yaml::write_yaml(cfg, file.path(p, "config.yml"))

  expected_file <- normalizePath(test_path("expected", "example_calls.csv"))
  old <- setwd(p)
  on.exit(setwd(old), add = TRUE)

  out <- capture.output(status <- suppressMessages(run_pipeline()))
  expect_equal(status, "paused")

  cfg$thresholds <- list(Nei = 0.06572, Allele_Fraction = 0.13621, IBS = 0.1191, SYN_EXT = 0.10432)
  yaml::write_yaml(cfg, "config.yml")
  out <- capture.output(status <- suppressMessages(run_pipeline()))
  expect_equal(status, "complete")

  report   <- read.csv("output/04_Classification_Output/Final_Comprehensive_Report.csv",
                       colClasses = "character", check.names = FALSE)
  expected <- read.csv(expected_file, colClasses = "character", check.names = FALSE)
  expect_equal(report[, names(expected)], expected)

  # Every clean match in the truth table is called correctly
  truth <- read.csv(example_data("synthetic_truth.csv"), colClasses = "character")
  clean <- truth[truth$scenario == "match", ]
  calls <- report$Consensus_Label[match(clean$short_name, report$Farmer_Sample_ID)]
  ok <- mapply(function(call, acc) call %in% strsplit(acc, "|", fixed = TRUE)[[1]],
               calls, clean$accepted_labels)
  expect_true(all(ok))

  out <- capture.output(suppressMessages(run_handover()))
  expect_true(file.exists("output/05_Handover_Output/Variety_Assignment_ForAnalysis.csv"))
})
