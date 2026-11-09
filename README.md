# Consensus variety identification pipeline

Author: Davis Gimode

An R pipeline for identifying crop varieties from SNP data. Farmer or market
samples are compared with a reference panel of known varieties, and several
distance methods vote on the best match. It was built for DNA fingerprinting
studies of varietal adoption and seed purity, and has been used on maize and
bean panels.

## What it does

1. **Reference characterization.** QC of markers and samples, distance matrices
   for the reference panel, synonym proposals with supporting evidence, and a
   per-variety signature (spread, distance to the nearest variety, quality
   class).
2. **Threshold validation.** Leave-one-out matching within the reference panel,
   with false negative and false positive rates for candidate thresholds.
3. **Score calculation.** Distance from every farmer sample to every reference
   variety with each method: Nei, IBS, allele fraction, and any distances
   computed elsewhere.
4. **Threshold decision support.** A false-positive rate for each candidate
   threshold, estimated from the farmer data. The pipeline pauses here until a
   threshold is entered for each method.
5. **Classification.** A consensus call per sample (four tiers), with match
   quality, separation from the next-best variety, mixture evidence, a sample
   state and a confidence level.

Separate tools produce a short, documented table for analysts outside
genomics, test how much the calls depend on each method, and help curate
synonyms by material class.

## Input formats

| Format | `data_format` | Notes |
|---|---|---|
| DArT two-row counts | `counts` | all methods available |
| 0/1/2 genotype calls | `numeric_standard` | allele fraction method is skipped |
| 0/2/1 genotype calls (DArT coding) | `numeric_dart` | allele fraction method is skipped |
| External distances | `external_<name>.csv` | farmer-by-reference distances from any other tool |

## Quick start

Keep the pipeline in one folder and each study in its own project folder.
Runs read and write only inside the project folder.

```r
pipeline <- "C:/tools/consensus_pipeline"   # wherever you saved this folder

# once per computer
source(file.path(pipeline, "tools/install_packages.R"))

# once per study: creates data/, output/ and config.yml
source(file.path(pipeline, "tools/new_project.R"))
new_project("D:/projects/maize_ss")

# put your files in data/, edit config.yml, then
setwd("D:/projects/maize_ss")
source(file.path(pipeline, "Run_pipeline.R"))   # steps 1-2, or 1-3 and a pause for thresholds
# enter thresholds in config.yml, then
source(file.path(pipeline, "Run_pipeline.R"))   # step 4
```

[docs/HOWTO.md](docs/HOWTO.md) walks through a full run, and
[docs/methods.md](docs/methods.md) describes the methods.

## Repository layout

```
Run_pipeline.R          runs the pipeline from config.yml
config_template.yml     settings, with defaults
R/                      pipeline steps (00 holds the shared distance functions)
tools/                  install, new project, handover, dendrogram explorer, post-hoc thresholds
benchmarks/             synthetic data, benchmark configs and checking scripts
docs/                   how-to and methods
```

## Benchmarks

`benchmarks/` holds a simulated panel with known answers in every input
format, and scripts to run it and compare outputs between versions of the
code. See [benchmarks/README.md](benchmarks/README.md).

## Requirements

R 4.3 or later, with tidyverse, reshape2, RColorBrewer, dendextend, yaml,
snpReady and SNPRelate (Bioconductor). `tools/install_packages.R` installs them.
