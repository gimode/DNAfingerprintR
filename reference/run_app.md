# Open the pipeline app

Opens a point-and-click interface in the browser: choose or create a
project, set up the input files, run each step, curate synonyms, choose
thresholds on an interactive plot, and view and download the results.
Every setting is saved to the project's `config.yml`, so a run started
in the app can be continued from the console and the other way round.

## Usage

``` r
run_app(project = ".", launch.browser = TRUE, port = NULL)
```

## Arguments

- project:

  Project folder to open. Defaults to the working directory.

- launch.browser:

  Open the app in the browser.

- port:

  Port to use; `NULL` picks one.

## Value

Runs until the app is closed.

## Details

Needs the shiny and DT packages.
