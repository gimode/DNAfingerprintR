# News

## Development version

- The install line now builds the user guide and methods article, so
  `vignette()` finds them offline. `remotes::install_github()` skips them by
  default, which left `vignette()` blank or showing another package's
  document.
- The methods article is now `DNAfingerprintR-methods`, since `methods` is
  also a vignette name in other packages.

## 2.1.0

First release as an R package. Assignments are unchanged on every benchmark;
the outputs that change are noted below.

- Installed as the `DNAfingerprintR` package, released under GPL-3. `run_pipeline()`,
  `run_handover()`, `explore_reference_dendrogram()`, `posthoc_thresholds()`
  and `compare_runs()` replace the scripts, so no paths to the pipeline are
  needed. `run_pipeline()` returns `"paused"` at the threshold pause instead
  of stopping with an error.
- `new_project()` creates a project folder with `data/`, `output/`,
  `config.yml`, an RStudio project file and `run_analysis.R`.
  `new_project(example = TRUE)` sets up a ready-to-run project on the example
  data, which ships in `inst/extdata/example/` (`example_data()`).
- `run_app()` opens a Shiny app with a tab for each step: project set-up,
  input checks and settings, synonym decisions, an interactive threshold
  plot, and results with downloads. It writes to the same `config.yml` and
  `output/`, and gives the same outputs as `run_pipeline()`.
- Automated tests in `tests/`: distances against direct calculations, the tier
  rules, metadata mapping, project setup, and a full run on the example data
  checked against stored calls. Benchmark tools moved to `dev/`, the example
  data generator to `data-raw/`.

- IBS keeps loci that are monomorphic among the samples in the call. SNPRelate
  drops them by default, so step 1 (references only) used fewer loci than
  step 3 (all samples), and IBS thresholds and farmer scores were on slightly
  different locus sets (2,354 vs 2,371 loci on the maize seed-sample set).
  Reference IBS distances and IBS thresholds move by up to about 0.004; farmer
  IBS scores and all calls on the benchmarks are unchanged.
- IBS also turns off SNPRelate's own MAF and missing-rate filters. From
  SNPRelate 1.44 the IBS function drops every locus with more than 1% missing
  calls by default, which changed IBS distances (by up to 0.1 on the example
  data) depending on the installed version. Results now match the
  pairwise-complete definition in every version.
- Scripts rewritten with short comments; the reasoning moved to
  the methods article, and the run guide to the user guide (both vignettes,
  also on the package website).
- Each study runs from its own project folder holding config.yml, data and
  outputs.
- Pipeline names in dendrogram labels are shown as written in the config, with
  an optional `pipeline_labels` setting for short names.
- Metadata columns have standard names (`short_name`, `reference`,
  `material_class`, `source`, `purported_variety`), and `metadata_columns` in
  the config maps any of them to other names. The synthetic metadata is a
  complete example.
- The dendrogram explorer and the handover take the material class from the
  `material_class` column instead of parsing variety names. The explorer
  writes its proposed decisions to its own output folder rather than over the
  decision file.
- Fixed the label check in step 3.5, which never counted an exact match as
  "Same", so `youden_J` and `pc_retention` in Threshold_Decision_Table.csv
  were wrong. Nothing else depended on them.
- Removed packages that were loaded but not used (ape, ggrepel, mclust,
  UpSetR, knitr).
- Added `benchmarks/`: a simulated panel with known answers in every input
  format, benchmark configs, and scripts to compare outputs between versions.

## 2.0.0

- All distance functions in one shared file (`R/00_distance_functions.R`).
- Every distance computed on loci called in both samples, without imputation.
  IBS runs on the un-imputed matrix, and the allele fraction distance uses
  fractions rather than raw counts, so it no longer depends on read depth.
  Allele fraction thresholds from earlier versions need to be re-derived.
- `Adjusted_Ho`, a depth-independent diversity estimate, alongside the called
  heterozygosity.
- Farmer samples scored against bins (median over the bin's references), with
  separation, second-component share, off-axis ratio and match quality, all
  computed from the methods that chose the consensus bin.
- Per-bin thresholds with a neighbour cap, shrinkage and a two-stage global
  value; reference quality classes.
- Synonym candidates scored on several lines of evidence, with a decision file
  for breeder calls and bin-aware split proposals.
- Leave-one-out validation records correct and incorrect calls, giving false
  negative and false positive rates for each threshold.
- Threshold decision support from the empirical null of unrelated pairs.
- Every active pipeline must have a threshold before step 4 runs.
- QC attrition reported per filter, with sensitivity to the settings.
- Sample states, confidence and mixture evidence in the final report.
- Cached outputs are recomputed when the pipeline version changes.
- Fixes: sample IDs read as numbers, `hclust()` failing on NA distances,
  asymmetric genotype calling from `round()`, QC flags always "OK" for numeric
  input, a non-terminating interactive loop under `Rscript`, and per-bin
  thresholds collapsing to a single value.
