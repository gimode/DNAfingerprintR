# ==============================================================================
# Title:       Shiny app
# Author:      Davis Gimode
# Description: This script holds run_app(), a point-and-click interface to the
#              pipeline. It calls the same functions as the console workflow
#              and keeps config.yml as the record of every setting.
#
# Workflow:
#   1. Start the app
#   2. Interface
#   3. Server: project and settings
#   4. Server: running steps
#   5. Server: curation
#   6. Server: thresholds
#   7. Server: results
# ==============================================================================


# 1. Start the app -------------------------------------------------------------

#' Open the pipeline app
#'
#' Opens a point-and-click interface in the browser: choose or create a
#' project, set up the input files, run each step, curate synonyms, choose
#' thresholds on an interactive plot, and view and download the results. Every
#' setting is saved to the project's `config.yml`, so a run started in the app
#' can be continued from the console and the other way round.
#'
#' Needs the shiny and DT packages.
#'
#' @param project Project folder to open. Defaults to the working directory.
#' @param launch.browser Open the app in the browser.
#' @param port Port to use; `NULL` picks one.
#' @return Runs until the app is closed.
#' @export
run_app <- function(project = ".", launch.browser = TRUE, port = NULL) {
  missing <- c("shiny", "DT")[!vapply(c("shiny", "DT"), requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("The app needs: ", paste(missing, collapse = ", "),
         ". Install with install.packages(c(\"", paste(missing, collapse = "\", \""), "\")).",
         call. = FALSE)
  }
  app <- shiny::shinyApp(app_ui(), app_server(normalizePath(project, winslash = "/")))
  shiny::runApp(app, launch.browser = launch.browser, port = port)
}


# 2. Interface -----------------------------------------------------------------

app_ui <- function() {
  s <- function(...) shiny::tags$span(...)

  shiny::navbarPage(
    title = "Consensus variety identification",
    id = "tabs",

    footer = shiny::div(
      style = "margin: 20px 15px;",
      shiny::tags$details(
        shiny::tags$summary("Log of the last run"),
        shiny::verbatimTextOutput("log")
      )
    ),

    shiny::tabPanel(
      "1. Project",
      shiny::fluidRow(
        shiny::column(
          6,
          shiny::h4("Current project"),
          shiny::verbatimTextOutput("project_path"),
          shiny::tableOutput("status"),
          shiny::helpText("Steps marked yes have outputs in the project's output folder.")
        ),
        shiny::column(
          6,
          shiny::h4("Open a project"),
          shiny::textInput("open_path", "Project folder", width = "100%"),
          shiny::actionButton("open_project", "Open"),
          shiny::hr(),
          shiny::h4("Create a project"),
          shiny::textInput("new_path", "New project folder", width = "100%"),
          shiny::actionButton("create_project", "Create empty project"),
          shiny::actionButton("create_example", "Create example project"),
          shiny::helpText("An empty project gets data/, output/ and config.yml; put your files in",
                          "data/ and continue on the next tab. The example project comes with a",
                          "simulated panel ready to run.")
        )
      )
    ),

    shiny::tabPanel(
      "2. Data and settings",
      shiny::fluidRow(
        shiny::column(
          5,
          shiny::h4("Input files"),
          shiny::uiOutput("file_settings"),
          shiny::h4("Metadata columns"),
          shiny::uiOutput("column_settings"),
          shiny::actionButton("save_settings", "Save settings", class = "btn-primary")
        ),
        shiny::column(
          7,
          shiny::h4("Checks"),
          shiny::tableOutput("checks"),
          shiny::h4("Metadata preview"),
          DT::DTOutput("meta_preview")
        )
      )
    ),

    shiny::tabPanel(
      "3. Curation",
      shiny::fluidRow(
        shiny::column(
          4,
          shiny::actionButton("run_12", "Run steps 1-2", class = "btn-primary"),
          shiny::helpText("QC, reference distances, synonym proposals and threshold validation.",
                          "Takes a minute or more on large panels."),
          shiny::h4("Reference panel"),
          shiny::tableOutput("panel_summary"),
          shiny::h4("Reference quality (Nei)"),
          shiny::tableOutput("quality_classes")
        ),
        shiny::column(
          8,
          shiny::h4("Synonym candidates"),
          shiny::helpText("Double-click a Breeder_Decision cell and type MERGE or KEEP. Save, then",
                          "run steps 1-2 again to apply the decisions."),
          DT::DTOutput("candidates"),
          shiny::actionButton("save_decisions", "Save decisions"),
          shiny::h4("Reference dendrogram"),
          shiny::uiOutput("dendrogram")
        )
      )
    ),

    shiny::tabPanel(
      "4. Thresholds",
      shiny::fluidRow(
        shiny::column(
          4,
          shiny::actionButton("run_3", "Run step 3: score farmer samples", class = "btn-primary"),
          shiny::hr(),
          shiny::sliderInput("fpr", "False-positive rate (share of unrelated pairs accepted)",
                             min = 0.005, max = 0.10, value = 0.03, step = 0.005),
          shiny::tableOutput("threshold_table"),
          shiny::h4("Thresholds to use"),
          shiny::uiOutput("threshold_inputs"),
          shiny::actionButton("save_thresholds", "Save thresholds", class = "btn-primary"),
          shiny::helpText("Values follow the slider; edit any of them before saving.")
        ),
        shiny::column(
          8,
          shiny::plotOutput("threshold_plot", height = "520px"),
          shiny::helpText(s("Black: each farmer sample's best-match distance. Red: distances of",
                            "unrelated sample-variety pairs. Dashed: threshold at the chosen rate;",
                            "dotted blue: the value now in config.yml."))
        )
      ),
      shiny::h4("Threshold decision table"),
      DT::DTOutput("decision_table")
    ),

    shiny::tabPanel(
      "5. Results",
      shiny::fluidRow(
        shiny::column(
          4,
          shiny::actionButton("run_4", "Run step 4: classify", class = "btn-primary"),
          shiny::actionButton("run_handover", "Prepare handover"),
          shiny::hr(),
          shiny::h4("Calls by category"),
          shiny::tableOutput("tier_table"),
          shiny::h4("Downloads"),
          shiny::downloadButton("dl_report", "Final report"),
          shiny::downloadButton("dl_handover", "Handover table"),
          shiny::downloadButton("dl_codebook", "Codebook")
        ),
        shiny::column(
          8,
          shiny::plotOutput("tier_plot", height = "320px"),
          DT::DTOutput("report")
        )
      )
    )
  )
}


app_server <- function(start_project) {
  function(input, output, session) {

    # 3. Server: project and settings ------------------------------------------
    project <- shiny::reactiveVal(start_project)
    refresh <- shiny::reactiveVal(0)
    log_text <- shiny::reactiveVal("")
    bump <- function() refresh(refresh() + 1)

    cfg <- shiny::reactive({
      refresh()
      f <- file.path(project(), "config.yml")
      if (file.exists(f)) yaml::read_yaml(f) else NULL
    })
    out_dir <- shiny::reactive({
      shiny::req(cfg())
      file.path(project(), cfg()$output_dir %||% "output")
    })
    read_out <- function(...) {
      f <- file.path(out_dir(), ...)
      if (file.exists(f)) read_csv_ids_as_character(f) else NULL
    }

    # Serve the output folder so PDFs can be shown in the page
    shiny::observe({
      shiny::req(cfg())
      if (dir.exists(out_dir())) shiny::addResourcePath("project_output", out_dir())
    })

    output$project_path <- shiny::renderText({
      if (is.null(cfg())) paste(project(), "\n(no config.yml here: open or create a project)") else project()
    })
    output$status <- shiny::renderTable({ refresh(); project_status(project()) })
    output$log <- shiny::renderText(log_text())

    switch_to <- function(path) {
      path <- normalizePath(path, winslash = "/", mustWork = FALSE)
      if (!file.exists(file.path(path, "config.yml"))) {
        shiny::showNotification("No config.yml in that folder.", type = "error")
        return(invisible(FALSE))
      }
      project(path)
      bump()
      shiny::showNotification(paste("Opened", path))
      invisible(TRUE)
    }

    shiny::observeEvent(input$open_project, switch_to(input$open_path))
    shiny::observeEvent(input$create_project, {
      shiny::req(nzchar(input$new_path))
      suppressMessages(new_project(input$new_path))
      switch_to(input$new_path)
    })
    shiny::observeEvent(input$create_example, {
      path <- if (nzchar(input$new_path)) input$new_path else file.path(getwd(), "demo")
      suppressMessages(new_project(path, example = TRUE))
      switch_to(path)
    })

    data_files <- shiny::reactive({
      refresh()
      f <- list.files(file.path(project(), "data"), pattern = "\\.csv$")
      file.path("data", f)
    })

    output$file_settings <- shiny::renderUI({
      c0 <- cfg(); shiny::req(c0)
      files <- data_files()
      builtin <- c("Nei", "Allele_Fraction", "IBS")
      ext <- external_pipelines(c0, project())
      shiny::tagList(
        shiny::selectInput("input_file", "Genotype file", choices = files,
                           selected = c0$input_file, width = "100%"),
        shiny::radioButtons("data_format", "Format", inline = TRUE,
                            choices = c("DArT counts" = "counts", "0/1/2" = "numeric_standard",
                                        "0/2/1" = "numeric_dart"),
                            selected = c0$data_format %||% "counts"),
        shiny::selectInput("metadata_file", "Metadata file", choices = files,
                           selected = c0$metadata_file, width = "100%"),
        shiny::checkboxGroupInput("pipelines", "Methods", inline = TRUE,
                                  choices = unique(c(builtin, ext)),
                                  selected = intersect(c0$pipelines, c(builtin, ext))),
        shiny::numericInput("synonym_height", "Synonym cut height (Nei)",
                            value = c0$initial_synonym_threshold %||% 0.01, step = 0.005)
      )
    })

    meta_header <- shiny::reactive({
      f <- input$metadata_file %||% cfg()$metadata_file
      shiny::req(f, file.exists(file.path(project(), f)))
      names(utils::read.csv(file.path(project(), f), nrows = 0))
    })

    output$column_settings <- shiny::renderUI({
      c0 <- cfg(); shiny::req(c0)
      hdr <- meta_header()
      mc <- c0$metadata_columns %||% list()
      pick <- function(id, label, role, optional = FALSE) {
        current <- mc[[role]] %||% METADATA_COLUMNS[[role]]
        choices <- if (optional) c("(none)" = "", hdr) else hdr
        shiny::selectInput(id, label, choices = choices,
                           selected = if (current %in% hdr) current else if (optional) "" else hdr[1])
      }
      group_choices <- hdr
      sources <- tryCatch({
        m <- read_metadata(file.path(project(), input$metadata_file %||% c0$metadata_file), mc)
        if ("source" %in% names(m)) sort(unique(stats::na.omit(m$source[m$source != ""]))) else character()
      }, error = function(e) character())
      shiny::tagList(
        pick("col_sample_id", "Sample ID", "sample_id"),
        pick("col_reference", "Reference variety ('None' for farmer samples)", "reference"),
        shiny::selectInput("col_group", "Group replicates by", choices = group_choices,
                           selected = c0$ref_names_with_reps %||% "reference"),
        pick("col_material", "Material class", "material_class", optional = TRUE),
        pick("col_source", "Source", "source", optional = TRUE),
        pick("col_purported", "Purported variety", "purported_variety", optional = TRUE),
        shiny::selectizeInput("trusted", "Trusted sources (label check)", choices = sources,
                              selected = intersect(c0$threshold_support$trusted_sources, sources),
                              multiple = TRUE)
      )
    })

    shiny::observeEvent(input$save_settings, {
      shiny::req(cfg())
      settings <- list(
        input_file = input$input_file,
        metadata_file = input$metadata_file,
        data_format = input$data_format,
        pipelines = input$pipelines,
        initial_synonym_threshold = input$synonym_height,
        ref_names_with_reps = input$col_group,
        "metadata_columns/sample_id" = input$col_sample_id,
        "metadata_columns/reference" = input$col_reference,
        "threshold_support/trusted_sources" = input$trusted
      )
      for (pair in list(c("col_material", "material_class"), c("col_source", "source"),
                        c("col_purported", "purported_variety"))) {
        v <- input[[pair[1]]]
        if (!is.null(v) && nzchar(v)) settings[[paste0("metadata_columns/", pair[2])]] <- v
      }
      write_config_settings(file.path(project(), "config.yml"), settings)
      bump()
      shiny::showNotification("Settings saved to config.yml")
    })

    output$checks <- shiny::renderTable({
      shiny::req(cfg())
      chk <- check_inputs(cfg(), project())
      if (nrow(chk) == 0) return(NULL)
      chk$level <- c(error = "Error", warning = "Note", ok = "OK")[chk$level]
      names(chk) <- c("", "Check")
      chk
    })

    output$meta_preview <- DT::renderDT({
      shiny::req(cfg(), file.exists(file.path(project(), cfg()$metadata_file)))
      m <- read_metadata(file.path(project(), cfg()$metadata_file), cfg()$metadata_columns)
      DT::datatable(m, options = list(pageLength = 8, scrollX = TRUE), rownames = FALSE)
    })


    # 4. Server: running steps -------------------------------------------------
    run_step <- function(label, fun) {
      c0 <- cfg(); shiny::req(c0)
      problems <- check_inputs(c0, project())
      if (any(problems$level == "error")) {
        shiny::showNotification("Fix the errors on the Data and settings tab first.", type = "error")
        return(invisible(FALSE))
      }
      r <- shiny::withProgress(message = label, value = 0.3, {
        run_logged(project(), fun(c0))
      })
      log_text(paste(r$log, collapse = "\n"))
      bump()
      if (r$ok) {
        shiny::showNotification(paste(label, "finished"))
      } else {
        shiny::showNotification(paste(label, "failed; see the log at the bottom of the page."),
                                type = "error", duration = NULL)
      }
      invisible(r$ok)
    }

    shiny::observeEvent(input$run_12, run_step("Steps 1-2", function(c0) {
      run_reference_characterization(c0)
      run_threshold_validation(c0)
    }))

    shiny::observeEvent(input$run_3, run_step("Step 3", function(c0) {
      run_score_calculation(c0)
      run_threshold_decision_support(c0)
    }))

    shiny::observeEvent(input$run_4, {
      c0 <- cfg(); shiny::req(c0)
      gate <- check_threshold_gate(c0, c0$pipelines,
                                   file.path(out_dir(), "03_Score_Calculation_Output"))
      if (!gate$ok) {
        shiny::showNotification(paste("Thresholds needed for:",
                                      paste(gate$missing, collapse = ", ")), type = "error")
        return()
      }
      run_step("Step 4", function(c0) run_classification(c0))
    })

    shiny::observeEvent(input$run_handover, run_step("Handover", function(c0) {
      run_handover_preprocessing(c0)
    }))


    # 5. Server: curation ------------------------------------------------------
    output$panel_summary <- shiny::renderTable({
      refresh()
      lk <- read_out("01_Reference_Characterization_Output", "Reference_Set_Lookup_Table.csv")
      qc <- read_out("01_Reference_Characterization_Output", "QC_Metrics_Summary.csv")
      shiny::req(lk)
      rows <- data.frame(Item = c("Variety names", "Bins after curation"),
                         Value = c(nrow(lk), length(unique(lk$representative_label))))
      if (!is.null(qc) && all(c("Metric", "After_QC") %in% names(qc))) {
        rows <- rbind(rows, data.frame(Item = paste(qc$Metric, "after QC"), Value = qc$After_QC))
      }
      rows
    })

    output$quality_classes <- shiny::renderTable({
      refresh()
      sig <- read_out("01_Reference_Characterization_Output", "Reference_Signatures.csv")
      shiny::req(sig, "Reference_Quality_Class" %in% names(sig))
      if ("Pipeline" %in% names(sig)) sig <- sig[sig$Pipeline == "Nei", ]
      as.data.frame(table(Class = sig$Reference_Quality_Class), responseName = "Bins")
    })

    candidates <- shiny::reactiveVal(NULL)
    shiny::observe({
      refresh()
      cand <- tryCatch(read_out("01_Reference_Characterization_Output", "Synonym_Candidates.csv"),
                       error = function(e) NULL)
      dec_path <- file.path(project(), cfg()$curation$decision_file %||% "data/Synonym_Decisions.csv")
      if (!is.null(cand) && file.exists(dec_path)) {
        dec <- read_csv_ids_as_character(dec_path)
        if (all(c("candidate_synonym", "Breeder_Decision") %in% names(dec))) {
          m <- match(cand$candidate_synonym, dec$candidate_synonym)
          cand$Breeder_Decision[!is.na(m)] <- dec$Breeder_Decision[m[!is.na(m)]]
        }
      }
      candidates(cand)
    })

    cand_cols <- c("Proposal_Type", "candidate_synonym", "proposed_representative",
                   "Verdict", "separability_auc", "bootstrap_support", "R_consensus",
                   "Breeder_Decision")

    output$candidates <- DT::renderDT({
      cand <- candidates(); shiny::req(cand, nrow(cand) > 0)
      show <- cand[, intersect(cand_cols, names(cand)), drop = FALSE]
      DT::datatable(show, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE),
                    editable = list(target = "cell",
                                    disable = list(columns = which(names(show) != "Breeder_Decision") - 1)))
    })

    shiny::observeEvent(input$candidates_cell_edit, {
      e <- input$candidates_cell_edit
      cand <- candidates()
      show_cols <- intersect(cand_cols, names(cand))
      col <- show_cols[e$col + 1]
      if (identical(col, "Breeder_Decision")) {
        cand$Breeder_Decision[e$row] <- toupper(trimws(e$value))
        candidates(cand)
      }
    })

    shiny::observeEvent(input$save_decisions, {
      cand <- candidates(); shiny::req(cand)
      bad <- setdiff(unique(cand$Breeder_Decision[!is.na(cand$Breeder_Decision)]), c("", "MERGE", "KEEP"))
      if (length(bad) > 0) {
        shiny::showNotification(paste("Use MERGE, KEEP or leave blank, not:", paste(bad, collapse = ", ")),
                                type = "error")
        return()
      }
      dec_rel <- cfg()$curation$decision_file %||% "data/Synonym_Decisions.csv"
      dec_path <- file.path(project(), dec_rel)
      dir.create(dirname(dec_path), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(cand[, intersect(c("candidate_synonym", "proposed_representative",
                                           "Breeder_Decision", "Breeder_Comment"), names(cand))],
                       dec_path, row.names = FALSE, na = "")
      if (is.null(cfg()$curation$decision_file)) {
        write_config_settings(file.path(project(), "config.yml"), list("curation/decision_file" = dec_rel))
      }
      bump()
      shiny::showNotification(paste("Decisions saved to", dec_rel, "- run steps 1-2 again to apply them."))
    })

    output$dendrogram <- shiny::renderUI({
      refresh()
      f <- file.path(out_dir(), "01_Reference_Characterization_Output", "All_Reference_Dendrogram.pdf")
      shiny::req(file.exists(f))
      src <- paste0("project_output/01_Reference_Characterization_Output/",
                    "All_Reference_Dendrogram.pdf?v=", refresh())
      shiny::tagList(
        shiny::tags$a(href = src, target = "_blank", "Open the dendrogram in a new tab"),
        shiny::tags$iframe(src = src, style = "width: 100%; height: 600px; border: 1px solid #ddd;")
      )
    })


    # 6. Server: thresholds ----------------------------------------------------
    shiny::observe({
      c0 <- cfg(); shiny::req(c0)
      shiny::updateSliderInput(session, "fpr", value = c0$threshold_support$target_fpr %||% 0.03)
    })

    tdata <- shiny::reactive({
      refresh()
      shiny::req(cfg())
      threshold_data(file.path(out_dir(), "03_Score_Calculation_Output"), cfg()$pipelines)
    })

    tsum <- shiny::reactive({
      d <- tdata(); shiny::req(length(d) > 0)
      s <- threshold_summary(d, input$fpr)
      s$in_config <- vapply(s$pipeline, function(p) {
        v <- cfg()$thresholds[[p]]
        if (is.numeric(v)) v else NA_real_
      }, numeric(1))
      s
    })

    output$threshold_table <- shiny::renderTable(tsum(), digits = 4)

    output$threshold_inputs <- shiny::renderUI({
      s <- tsum()
      shiny::tagList(lapply(seq_len(nrow(s)), function(i) {
        shiny::numericInput(paste0("thr_", s$pipeline[i]), s$pipeline[i],
                            value = s$threshold[i], step = 0.001)
      }))
    })

    output$threshold_plot <- shiny::renderPlot({
      d <- tdata(); s <- tsum()
      shiny::req(length(d) > 0)
      n <- length(d)
      graphics::par(mfrow = c(ceiling(n / 2), min(n, 2)), mar = c(4, 4, 2.5, 1))
      for (p in names(d)) {
        nd <- stats::density(d[[p]]$null, na.rm = TRUE)
        bd <- stats::density(d[[p]]$best, na.rm = TRUE)
        graphics::plot(nd, main = p, xlab = "Distance", ylab = "Density",
                       ylim = c(0, max(nd$y, bd$y)), col = NA,
                       xlim = range(c(nd$x, bd$x)))
        graphics::polygon(nd, col = grDevices::rgb(0.8, 0.2, 0.2, 0.35), border = NA)
        graphics::lines(bd, lwd = 2)
        thr <- input[[paste0("thr_", p)]] %||% s$threshold[s$pipeline == p]
        graphics::abline(v = thr, lty = 2, lwd = 2)
        cur <- s$in_config[s$pipeline == p]
        if (!is.na(cur)) graphics::abline(v = cur, lty = 3, lwd = 2, col = "#0072B2")
      }
    })

    output$decision_table <- DT::renderDT({
      refresh()
      tab <- read_out("03_Score_Calculation_Output", "Threshold_Decision_Table.csv")
      shiny::req(tab)
      DT::datatable(tab, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
    })

    shiny::observeEvent(input$save_thresholds, {
      s <- tsum()
      values <- stats::setNames(lapply(s$pipeline, function(p) input[[paste0("thr_", p)]]), s$pipeline)
      if (any(vapply(values, function(v) is.null(v) || is.na(v), logical(1)))) {
        shiny::showNotification("Every method needs a value.", type = "error")
        return()
      }
      write_config_settings(file.path(project(), "config.yml"),
                            list(thresholds = values, "threshold_support/target_fpr" = input$fpr))
      bump()
      shiny::showNotification("Thresholds saved to config.yml. Run step 4 on the Results tab.")
    })


    # 7. Server: results -------------------------------------------------------
    report <- shiny::reactive({
      refresh()
      read_out("04_Classification_Output", "Final_Comprehensive_Report.csv")
    })

    output$tier_table <- shiny::renderTable({
      r <- report(); shiny::req(r)
      tab <- as.data.frame(table(Tier = r$Tier, Category = r$Category), responseName = "Samples")
      tab <- tab[tab$Samples > 0, ]
      tab[order(tab$Tier), ]
    })

    output$tier_plot <- shiny::renderPlot({
      r <- report(); shiny::req(r)
      counts <- sort(table(r$Category), decreasing = TRUE)
      graphics::par(mar = c(4, 14, 1, 1))
      graphics::barplot(rev(counts), horiz = TRUE, las = 1, xlab = "Farmer samples",
                        col = "#56B4E9", border = NA)
    })

    output$report <- DT::renderDT({
      r <- report(); shiny::req(r)
      keep <- intersect(c("Farmer_Sample_ID", "Consensus_Label", "Tier", "Category",
                          "Sample_State", "Confidence", "Match_Quality", "Separation",
                          "QC_Flag"), names(r))
      DT::datatable(r[, keep], rownames = FALSE,
                    options = list(pageLength = 15, scrollX = TRUE))
    })

    download <- function(...) {
      parts <- c(...)
      shiny::downloadHandler(
        filename = function() parts[length(parts)],
        content = function(file) {
          src <- do.call(file.path, as.list(c(out_dir(), parts)))
          shiny::validate(shiny::need(file.exists(src), "Not created yet."))
          file.copy(src, file)
        }
      )
    }
    output$dl_report   <- download("04_Classification_Output", "Final_Comprehensive_Report.csv")
    output$dl_handover <- download("05_Handover_Output", "Variety_Assignment_ForAnalysis.csv")
    output$dl_codebook <- download("05_Handover_Output", "Variety_Assignment_Codebook.csv")
  }
}
