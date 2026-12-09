# Compare the outputs of two runs

Every CSV found in both output folders (matched by path) is compared
cell by cell. Numbers count as equal when they differ by no more than
`tolerance`; everything else must match exactly. Rows are compared in
file order.

## Usage

``` r
compare_runs(
  old_dir,
  new_dir,
  tolerance = 1e-09,
  ignore = "Variety_Assignment_RunConstants.csv"
)
```

## Arguments

- old_dir, new_dir:

  Output folders of the two runs.

- tolerance:

  Largest numeric difference treated as equal.

- ignore:

  File names to skip, such as files holding run dates.

## Value

Invisibly, a data frame with one row per file: `file`, `status` (`same`,
`DIFF`, `only in old` or `only in new`) and `detail`.

## Examples

``` r
if (FALSE) { # \dontrun{
compare_runs("D:/projects/old_run/output", "output")
} # }
```
