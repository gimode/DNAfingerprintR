# Create a project folder

Creates a folder for one study with `data/`, `output/`, a `config.yml`
copied from the template, an RStudio project file and a `run_analysis.R`
script with the steps. Existing files are never overwritten.

## Usage

``` r
new_project(path, example = FALSE)
```

## Arguments

- path:

  Folder to create. A relative path is created inside the working
  directory.

- example:

  Copy the example data and a matching config into the project.

## Value

Invisibly, the full path of the project folder.

## Details

With `example = TRUE`, the synthetic example panel is copied into
`data/` and `config.yml` is set up to run it, so the whole pipeline can
be tried before using real data.
