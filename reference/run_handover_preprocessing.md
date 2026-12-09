# Prepare the handover table

Turns the step 4 report into a short table with a codebook, for analysts
outside genomics, and tests how much the calls depend on each pipeline.
It reads the pipeline outputs and writes only to `05_Handover_Output/`.

## Usage

``` r
run_handover_preprocessing(
  config = "config.yml",
  keep_pipelines = NULL,
  drop_pipelines = NULL,
  consensus_rule = "majority",
  out_subdir = "05_Handover_Output",
  plain_names = TRUE,
  make_dendrograms = TRUE,
  scenarios_only = FALSE,
  allow_orphans = FALSE,
  percentile = 0.95
)

run_handover(...)
```

## Arguments

- config:

  Path to the project's config file, or a config list.

- keep_pipelines, drop_pipelines:

  Pipelines to keep or drop. The consensus is re-derived from the
  pipelines kept. Default: all pipelines.

- consensus_rule:

  `"majority"` (as in step 4) or `"plurality"`.

- out_subdir:

  Output folder inside `output_dir`.

- plain_names:

  Use plain column names in the handover table.

- make_dendrograms:

  Draw dendrograms for the re-derived tiers.

- scenarios_only:

  Write only the drop-one sensitivity table.

- allow_orphans:

  Write the table even if the integrity check fails.

- percentile:

  Quantile used for the permissive threshold candidate.

- ...:

  Arguments passed to `run_handover_preprocessing()`.

## Value

Invisibly, a list with the sensitivity table, handover table, codebook
and run constants.
