# Rebuild the threshold decision table for an existing run

Useful for revisiting the thresholds of a finished or archived run, or
for trying another target false-positive rate without editing the
config.

## Usage

``` r
posthoc_thresholds(
  config_file = "config.yml",
  output_dir = NULL,
  target_fpr = NULL
)
```

## Arguments

- config_file:

  Path to the project's config file (threshold settings, pipelines and
  metadata are read from it).

- output_dir:

  Run to assess. `NULL` uses `output_dir` from the config.

- target_fpr:

  Target false-positive rate for this table only. `NULL` uses the config
  value.

## Value

Invisibly, the decision table, recommended values and per-variety
diagnostic.
