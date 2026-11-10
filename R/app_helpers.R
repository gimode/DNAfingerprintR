# ==============================================================================
# Title:       App helpers
# Author:      Davis Gimode
# Description: This script holds the non-interface parts of the Shiny app:
#              editing config.yml while keeping its comments, checking input
#              files, reading project status, preparing threshold data and
#              running steps with a captured log.
#
# Workflow:
#   1. Editing config.yml
#   2. Input checks
#   3. Project status
#   4. Threshold explorer data
#   5. Running a step with a log
# ==============================================================================


# 1. Editing config.yml --------------------------------------------------------

# A value written the way it should appear in YAML
yaml_value <- function(value) {
  if (is.null(value) || length(value) == 0) return("[]")
  if (is.list(value)) {
    items <- vapply(names(value), function(k) paste0(k, ": ", yaml_value(value[[k]])), character(1))
    return(paste0("{", paste(items, collapse = ", "), "}"))
  }
  if (is.logical(value) && length(value) == 1) return(if (isTRUE(value)) "true" else "false")
  if (is.numeric(value) && length(value) == 1) return(format(value, digits = 10, trim = TRUE))
  quoted <- paste0('"', gsub('"', '\\\\"', as.character(value)), '"')
  if (length(value) == 1) quoted else paste0("[", paste(quoted, collapse = ", "), "]")
}

# Set one setting in the lines of config.yml, keeping every comment. `key` is
# a top-level name ("data_format") or parent/child ("metadata_columns/source").
config_set <- function(lines, key, value) {

  parts <- strsplit(key, "/", fixed = TRUE)[[1]]
  text  <- yaml_value(value)

  # Lines of a block: everything after the parent line until the next
  # top-level key
  block_end <- function(start) {
    nxt <- which(seq_along(lines) > start & grepl("^[A-Za-z_]", lines))
    if (length(nxt) == 0) length(lines) else nxt[1] - 1
  }

  if (length(parts) == 1) {
    hit <- grep(paste0("^", parts, ":"), lines)
    if (length(hit) == 0) return(c(lines, paste0(parts, ": ", text)))
    # A block value (e.g. thresholds) replaces the key line; its old child
    # lines are removed, comments kept
    end <- block_end(hit[1])
    children <- if (end > hit[1]) (hit[1] + 1):end else integer(0)
    drop <- children[grepl("^\\s+[A-Za-z_\"'-]", lines[children])]
    lines[hit[1]] <- paste0(parts, ": ", text)
    if (length(drop) > 0) lines <- lines[-drop]
    return(lines)
  }

  parent <- grep(paste0("^", parts[1], ":"), lines)
  if (length(parent) == 0) {
    return(c(lines, paste0(parts[1], ":"), paste0("  ", parts[2], ": ", text)))
  }
  end  <- block_end(parent[1])
  rows <- if (end > parent[1]) (parent[1] + 1):end else integer(0)
  hit  <- rows[grepl(paste0("^\\s+", parts[2], ":"), lines[rows])]

  if (length(hit) > 0) {
    indent <- sub("^(\\s+).*", "\\1", lines[hit[1]])
    # Drop a nested list that followed the old value (lines indented deeper)
    k <- hit[1] + 1
    while (k <= end && grepl(paste0("^", indent, "\\s+-"), lines[k])) k <- k + 1
    drop <- if (k > hit[1] + 1) (hit[1] + 1):(k - 1) else integer(0)
    lines[hit[1]] <- paste0(indent, parts[2], ": ", text)
    if (length(drop) > 0) lines <- lines[-drop]
  } else {
    lines <- append(lines, paste0("  ", parts[2], ": ", text), after = parent[1])
  }
  lines
}

# Apply several settings to config.yml and check that the file reads back with
# the intended values. Falls back to writing plain YAML if the edit cannot be
# placed, so a setting is never silently lost.
write_config_settings <- function(path, settings) {

  lines <- readLines(path, warn = FALSE)
  for (key in names(settings)) lines <- config_set(lines, key, settings[[key]])

  parsed <- tryCatch(yaml::yaml.load(paste(lines, collapse = "\n")), error = function(e) NULL)
  ok <- !is.null(parsed) && all(vapply(names(settings), function(key) {
    parts <- strsplit(key, "/", fixed = TRUE)[[1]]
    got <- if (length(parts) == 1) parsed[[parts]] else parsed[[parts[1]]][[parts[2]]]
    want <- settings[[key]]
    if (is.list(want)) want <- lapply(want, function(v) v)
    isTRUE(all.equal(unlist(got), unlist(want), check.attributes = FALSE)) ||
      (length(want) == 0 && length(got) == 0)
  }, logical(1)))

  if (ok) {
    writeLines(lines, path)
  } else {
    cfg <- yaml::read_yaml(path)
    for (key in names(settings)) {
      parts <- strsplit(key, "/", fixed = TRUE)[[1]]
      if (length(parts) == 1) cfg[[parts]] <- settings[[key]] else cfg[[parts[1]]][[parts[2]]] <- settings[[key]]
    }
    yaml::write_yaml(cfg, path)
  }
  invisible(ok)
}


# 2. Input checks --------------------------------------------------------------

# Problems with the input files that would stop or mislead a run. Returns a
# data frame with columns level ("error", "warning", "ok") and message.
check_inputs <- function(config, project_dir = ".") {

  out <- list()
  add <- function(level, msg) out[[length(out) + 1]] <<- data.frame(level = level, message = msg)
  path <- function(p) if (is.null(p)) "" else file.path(project_dir, p)

  meta_ok <- !is.null(config$metadata_file) && file.exists(path(config$metadata_file))
  geno_ok <- !is.null(config$input_file) && file.exists(path(config$input_file))
  if (!meta_ok) add("error", paste("Metadata file not found:", config$metadata_file))
  if (!geno_ok) add("error", paste("Genotype file not found:", config$input_file))

  if (meta_ok) {
    meta <- read_metadata(path(config$metadata_file), config$metadata_columns)

    for (role in c("short_name", "reference")) {
      if (!role %in% names(meta)) add("error", paste0("Metadata has no '", role,
                                                     "' column (map it under metadata columns)"))
    }

    if (all(c("short_name", "reference") %in% names(meta))) {
      dup <- unique(meta$short_name[duplicated(meta$short_name)])
      if (length(dup) > 0) add("error", paste0(length(dup), " duplicated sample IDs, e.g. ", dup[1]))

      blank <- sum(is.na(meta$reference) | trimws(meta$reference) == "")
      if (blank > 0) add("error", paste0(blank, " samples have a blank reference; farmer samples need 'None'"))

      n_ref <- sum(!is.na(meta$reference) & meta$reference != "None" & trimws(meta$reference) != "")
      group <- config$ref_names_with_reps %||% "reference"
      if (!group %in% names(meta)) {
        add("error", paste0("Replicate grouping column '", group, "' not found in the metadata"))
      } else {
        refs <- meta[!is.na(meta$reference) & meta$reference != "None", ]
        add("ok", paste0(n_ref, " reference samples in ", length(unique(refs[[group]])),
                         " varieties; ", sum(meta$reference == "None", na.rm = TRUE), " farmer samples"))
      }
    }

    for (role in c("material_class", "source", "purported_variety")) {
      if (!role %in% names(meta)) add("warning", paste0("No '", role, "' column (optional)"))
    }
    if (length(config$threshold_support$trusted_sources) > 0 &&
        !all(c("source", "purported_variety") %in% names(meta))) {
      add("warning", "Trusted sources are set, but the label check needs both source and purported variety")
    }

    if (geno_ok && "short_name" %in% names(meta)) {
      header <- names(utils::read.csv(path(config$input_file), nrows = 0, check.names = FALSE))[-1]
      missing_meta <- setdiff(header, meta$short_name)
      if (length(missing_meta) > 0) {
        add("warning", paste0(length(missing_meta), " genotype columns have no metadata row, e.g. ",
                              missing_meta[1]))
      } else {
        add("ok", paste0("All ", length(header), " genotyped samples have metadata"))
      }
    }
  }

  ext <- external_pipelines(config, project_dir)
  not_listed <- setdiff(ext, config$pipelines)
  if (length(not_listed) > 0) {
    add("warning", paste0("External file(s) found but not selected: ", paste(not_listed, collapse = ", ")))
  }

  if (length(out) == 0) return(data.frame(level = character(), message = character()))
  do.call(rbind, out)
}

# Names of the external pipelines whose files match external_pattern
external_pipelines <- function(config, project_dir = ".") {
  if (is.null(config$external_pattern)) return(character())
  files <- Sys.glob(file.path(project_dir, config$external_pattern))
  sub("^external_", "", sub("\\.csv$", "", basename(files)))
}


# 3. Project status ------------------------------------------------------------

# Which steps have outputs in the project's output folder
project_status <- function(project_dir) {
  cfg_path <- file.path(project_dir, "config.yml")
  if (!file.exists(cfg_path)) return(NULL)
  cfg <- yaml::read_yaml(cfg_path)
  out <- file.path(project_dir, cfg$output_dir %||% "output")
  done <- c(
    "Step 1: reference characterization" = file.exists(file.path(out, "01_Reference_Characterization_Output", "Reference_Signatures.csv")),
    "Step 2: threshold validation"       = file.exists(file.path(out, "02_Threshold_Validation_Output", "Threshold_Suggestions.csv")),
    "Step 3: score calculation"          = file.exists(file.path(out, "03_Score_Calculation_Output", "Farmer_vs_Reference_Distributions.pdf")),
    "Thresholds entered"                 = all(vapply(cfg$pipelines, function(p) !is.null(cfg$thresholds[[p]]), logical(1))),
    "Step 4: classification"             = file.exists(file.path(out, "04_Classification_Output", "Final_Comprehensive_Report.csv")),
    "Handover"                           = file.exists(file.path(out, "05_Handover_Output", "Variety_Assignment_ForAnalysis.csv"))
  )
  data.frame(Step = names(done), Done = ifelse(done, "yes", "-"), row.names = NULL)
}


# 4. Threshold explorer data ---------------------------------------------------

# Farmer best-match distances and the unrelated-pair null for each pipeline,
# from the step 3 bin-level scores
threshold_data <- function(score_dir, pipelines) {
  out <- list()
  for (p in pipelines) {
    f <- file.path(score_dir, paste0("Variety_Level_Scores_", p, ".csv"))
    if (!file.exists(f)) next
    sc <- tds_read(f)
    bm <- tds_best_match(sc)
    assignment <- data.frame(Farmer_Sample_ID = bm$Farmer_Sample_ID,
                             assigned_label   = bm$Representative_Label,
                             stringsAsFactors = FALSE)
    out[[p]] <- list(best = bm$Distance[is.finite(bm$Distance)],
                     null = tds_pooled_null(sc, assignment))
  }
  out
}

# Threshold, realised null FPR and farmer pass rate at one target FPR
threshold_summary <- function(tdata, target_fpr) {
  if (length(tdata) == 0) return(data.frame())
  do.call(rbind, lapply(names(tdata), function(p) {
    t <- tds_threshold_from_null(tdata[[p]]$null, target_fpr)
    data.frame(pipeline    = p,
               threshold   = round(t, 5),
               null_fpr    = round(mean(tdata[[p]]$null <= t), 4),
               farmer_pass = round(mean(tdata[[p]]$best <= t), 3))
  }))
}


# 5. Running a step with a log -------------------------------------------------

# Run an expression inside the project folder, capturing printed output and
# messages. Returns list(ok, log, value).
run_logged <- function(project_dir, expr) {
  log_file <- tempfile(fileext = ".log")
  con    <- file(log_file, open = "wt")
  old_wd <- setwd(project_dir)
  sink(con)
  sink(con, type = "message")

  restored <- FALSE
  restore <- function() {
    if (restored) return(invisible())
    sink(type = "message")
    sink()
    close(con)
    setwd(old_wd)
    restored <<- TRUE
  }
  on.exit(restore(), add = TRUE)

  result <- tryCatch(list(ok = TRUE, value = force(expr)),
                     error = function(e) {
                       message("ERROR: ", conditionMessage(e))
                       list(ok = FALSE, value = NULL)
                     })
  restore()
  result$log <- readLines(log_file, warn = FALSE)
  result
}
