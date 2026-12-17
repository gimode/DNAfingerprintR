# DNAfingerprintR

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25027099.svg)](https://doi.org/10.5281/zenodo.25027099)
[![R-CMD-check](https://github.com/gimode/DNAfingerprintR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gimode/DNAfingerprintR/actions/workflows/R-CMD-check.yaml)

**A consensus pipeline for identifying crop varieties in pooled field
samples from SNP data**

Author: Davis Gimode ([ORCID](https://orcid.org/0000-0001-7818-221X))

Website: <https://gimode.github.io/DNAfingerprintR>

DNAfingerprintR identifies the varieties grown by farmers from the SNP
fingerprints of field samples, including samples pooled from several
plants. Each sample is compared with a reference panel of known
varieties, and several distance methods vote on the best match. It was
built for DNA fingerprinting studies of varietal adoption and seed
purity, and has been used on maize and bean panels.

## What it does

1.  **Reference characterization.** QC of markers and samples, distance
    matrices for the reference panel, synonym proposals with supporting
    evidence, and a per-variety signature (spread, distance to the
    nearest variety, quality class).
2.  **Threshold validation.** Leave-one-out matching within the
    reference panel, with false negative and false positive rates for
    candidate thresholds.
3.  **Score calculation.** Distance from every farmer sample to every
    reference variety with each method: Nei, IBS, allele fraction, and
    any distances computed elsewhere.
4.  **Threshold decision support.** A false-positive rate for each
    candidate threshold, estimated from the farmer data. The pipeline
    pauses here until a threshold is entered for each method.
5.  **Classification.** A consensus call per sample (four tiers), with
    match quality, separation from the next-best variety, mixture
    evidence, a sample state and a confidence level.

Separate tools produce a short, documented table for analysts outside
genomics, test how much the calls depend on each method, and help curate
synonyms by material class.

## Input formats

| Format | `data_format` | Notes |
|----|----|----|
| DArT two-row counts | `counts` | all methods available |
| 0/1/2 genotype calls | `numeric_standard` | allele fraction method is skipped |
| 0/2/1 genotype calls (DArT coding) | `numeric_dart` | allele fraction method is skipped |
| External distances | `external_<name>.csv` | farmer-by-reference distances from any other tool |

## Install

SNPRelate and impute come from Bioconductor, so install them first:

``` r

install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("SNPRelate", "impute"))
remotes::install_github("gimode/DNAfingerprintR",
                        dependencies = TRUE, build_vignettes = TRUE)
```

## Try it on the example data

The package ships a simulated panel of 245 samples on 2,000 markers,
with an answer key, covering clean matches, synonyms, varieties missing
from the reference set, mixtures and failed samples.

``` r

library(DNAfingerprintR)
new_project("demo", example = TRUE)   # creates demo/ with the data and a config
```

Open `demo/demo.Rproj` in RStudio and follow `run_analysis.R`. The
example files are also available directly through
[`example_data()`](https://gimode.github.io/DNAfingerprintR/reference/example_data.md),
and `example_data("synthetic_metadata.csv")` doubles as a metadata
template.

## Quick start with your own data

``` r

library(DNAfingerprintR)
new_project("D:/projects/maize_ss")   # creates the project folder
```

Put your files in `data/`, edit `config.yml`, open `maize_ss.Rproj`,
then:

``` r

run_pipeline()   # steps 1-2, or 1-3 and a pause for thresholds
# enter thresholds in config.yml, then
run_pipeline()   # step 4
run_handover()   # short table and codebook for analysts
```

Or do the same with buttons:
[`run_app()`](https://gimode.github.io/DNAfingerprintR/reference/run_app.md)
opens an app with a tab for each step, including an interactive plot for
choosing thresholds (needs the shiny and DT packages).

Each study keeps its settings, data and results in its own folder; the
package itself is never written to.

The user guide walks through a full run, and the methods article
describes how each step works. Both are on the [package
website](https://gimode.github.io/DNAfingerprintR), and are installed
with the package when it is installed as shown above:

``` r

vignette("DNAfingerprintR", package = "DNAfingerprintR")          # user guide
vignette("DNAfingerprintR-methods", package = "DNAfingerprintR")  # methods
```

## Functions

| Function | Use |
|----|----|
| [`new_project()`](https://gimode.github.io/DNAfingerprintR/reference/new_project.md) | create a project folder (optionally with the example data) |
| [`run_pipeline()`](https://gimode.github.io/DNAfingerprintR/reference/run_pipeline.md) | run the pipeline from the project’s config.yml |
| [`run_app()`](https://gimode.github.io/DNAfingerprintR/reference/run_app.md) | the same steps in a point-and-click app |
| [`run_handover()`](https://gimode.github.io/DNAfingerprintR/reference/run_handover_preprocessing.md) | build the handover table and codebook |
| [`explore_reference_dendrogram()`](https://gimode.github.io/DNAfingerprintR/reference/explore_reference_dendrogram.md) | propose synonyms with a cut height per material class |
| [`posthoc_thresholds()`](https://gimode.github.io/DNAfingerprintR/reference/posthoc_thresholds.md) | rebuild the threshold table for an existing run |
| [`compare_runs()`](https://gimode.github.io/DNAfingerprintR/reference/compare_runs.md) | compare the outputs of two runs |
| [`example_data()`](https://gimode.github.io/DNAfingerprintR/reference/example_data.md) | locate the example files |

## Repository layout

    R/                  package code (00-05 are the pipeline steps)
    inst/extdata/       example data
    inst/templates/     config, run script and RStudio project templates
    tests/              automated tests, including a full run on the example data
    vignettes/          user guide and methods (the website's articles)
    data-raw/           script that generates the example data
    dev/                benchmark tools for checking changes to the code

## Development

`tests/` runs on every change: unit tests for the distances and the tier
rules, and a full run on the example data checked against stored calls.
`dev/` holds benchmark tools that compare every output of a run with a
reference run; see
[dev/README.md](https://gimode.github.io/DNAfingerprintR/dev/README.md).

## Citation

If you use DNAfingerprintR, please cite it:

> Gimode D (2026). DNAfingerprintR: a consensus pipeline for identifying
> crop varieties in pooled field samples from SNP data. Zenodo.
> <https://doi.org/10.5281/zenodo.25027099>

This DOI always points to the latest release; the Zenodo record also
lists a DOI for each version. `citation("DNAfingerprintR")` gives the
same reference in R.

## License

GPL-3. See
[LICENSE.md](https://gimode.github.io/DNAfingerprintR/LICENSE.md).

## Requirements

R 4.3 or later. Dependencies (dplyr, tidyr, ggplot2, dendextend,
reshape2, RColorBrewer, yaml, snpReady, SNPRelate) are installed with
the package; the app also needs shiny and DT.
