# Run the pipeline

Runs the steps set by `run_mode` in the project's config file. Steps
whose outputs already exist are skipped unless `force_recalculate` is
true or the outputs came from a different pipeline version. The first
time step 3 runs, the pipeline pauses so thresholds can be entered in
the config; run it again afterwards to finish.

## Usage

``` r
run_pipeline(config_file = "config.yml")
```

## Arguments

- config_file:

  Path to the project's config file.

## Value

Invisibly, one of `"curation_complete"`, `"paused"` or `"complete"`.

## Details

Paths in the config are read relative to the working directory, so call
this from the project folder (opening the project's `.Rproj` file does
that).
