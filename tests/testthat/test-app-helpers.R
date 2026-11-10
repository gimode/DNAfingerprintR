test_that("config_set changes values and keeps comments", {
  lines <- readLines(system.file("templates", "config_template.yml", package = "consensuspipeline"))
  n_comments <- sum(grepl("^\\s*#", lines))

  settings <- list(
    data_format = "numeric_standard",
    pipelines = c("Nei", "IBS", "maize_DAP"),
    initial_synonym_threshold = 0.05,
    "metadata_columns/material_class" = "cross_type",
    "threshold_support/trusted_sources" = c("Seed company", "Agro-dealer"),
    thresholds = list(Nei = 0.046, IBS = 0.08)
  )
  f <- tempfile(fileext = ".yml")
  writeLines(lines, f)
  expect_true(consensuspipeline:::write_config_settings(f, settings))

  cfg <- yaml::read_yaml(f)
  expect_equal(cfg$data_format, "numeric_standard")
  expect_equal(cfg$pipelines, c("Nei", "IBS", "maize_DAP"))
  expect_equal(cfg$initial_synonym_threshold, 0.05)
  expect_equal(cfg$metadata_columns$material_class, "cross_type")
  expect_equal(cfg$metadata_columns$source, "source")
  expect_equal(cfg$threshold_support$trusted_sources, c("Seed company", "Agro-dealer"))
  expect_equal(cfg$threshold_support$target_fpr, 0.03)
  expect_equal(cfg$thresholds, list(Nei = 0.046, IBS = 0.08))
  expect_gte(sum(grepl("^\\s*#", readLines(f))), n_comments - 1)

  # Writing again replaces rather than duplicates
  consensuspipeline:::write_config_settings(f, list(thresholds = list(Nei = 0.05),
    "threshold_support/trusted_sources" = "Seed company"))
  cfg <- yaml::read_yaml(f)
  expect_equal(cfg$thresholds, list(Nei = 0.05))
  expect_equal(cfg$threshold_support$trusted_sources, "Seed company")
  expect_length(cfg$threshold_support$similar_families, 0)
})

test_that("nested lists are replaced cleanly", {
  p <- file.path(tempdir(), "cfg_nested")
  unlink(p, recursive = TRUE)
  suppressMessages(new_project(p, example = TRUE))
  f <- file.path(p, "config.yml")
  consensuspipeline:::write_config_settings(f, list("threshold_support/trusted_sources" = c("A", "B")))
  cfg <- yaml::read_yaml(f)
  expect_equal(cfg$threshold_support$trusted_sources, c("A", "B"))
  expect_length(cfg$threshold_support$similar_families, 2)
})

test_that("input checks catch blank references and missing files", {
  p <- file.path(tempdir(), "chk_proj")
  unlink(p, recursive = TRUE)
  suppressMessages(new_project(p, example = TRUE))
  cfg <- yaml::read_yaml(file.path(p, "config.yml"))
  chk <- consensuspipeline:::check_inputs(cfg, p)
  expect_false(any(chk$level == "error"))

  meta <- read.csv(file.path(p, cfg$metadata_file), colClasses = "character")
  meta$reference[meta$reference == "None"][1:3] <- ""
  write.csv(meta, file.path(p, cfg$metadata_file), row.names = FALSE)
  chk <- consensuspipeline:::check_inputs(cfg, p)
  expect_true(any(grepl("blank reference", chk$message)))

  cfg$input_file <- "data/missing.csv"
  chk <- consensuspipeline:::check_inputs(cfg, p)
  expect_true(any(chk$level == "error" & grepl("Genotype file not found", chk$message)))
})

test_that("run_logged captures output and errors and restores the folder", {
  wd <- getwd()
  r <- consensuspipeline:::run_logged(tempdir(), { cat("hello\n"); message("note"); 42 })
  expect_true(r$ok)
  expect_equal(r$value, 42)
  expect_true(all(c("hello", "note") %in% r$log))
  r <- consensuspipeline:::run_logged(tempdir(), stop("boom"))
  expect_false(r$ok)
  expect_true(any(grepl("boom", r$log)))
  expect_equal(getwd(), wd)
})
