# News

## Unreleased

Cleanup for public release. Assignments and scores are unchanged on every
benchmark; the label-check columns and explorer outputs change as noted below.

- Scripts rewritten with short comments; the reasoning moved to
  `docs/methods.md`, and the run guide to `docs/HOWTO.md`.
- Helper scripts moved to `tools/`. Added `tools/install_packages.R` and
  `config_template.yml`. Scripts no longer install packages while running.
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
