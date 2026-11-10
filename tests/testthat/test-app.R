test_that("the app interface builds and the server starts on a project", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("DT")

  ui <- app_ui()
  expect_s3_class(ui, "shiny.tag.list")

  proj <- file.path(tempfile("app"), "demo")
  dir.create(dirname(proj))
  suppressMessages(new_project(proj, example = TRUE))

  shiny::testServer(app_server(normalizePath(proj, winslash = "/")), {
    expect_equal(project(), normalizePath(proj, winslash = "/"))
    expect_true(file.exists(file.path(out_dir())))
    expect_true(all(c("Nei", "IBS") %in% cfg()$pipelines))
  })
})
