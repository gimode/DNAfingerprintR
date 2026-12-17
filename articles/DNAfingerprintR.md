# How to run the pipeline, step by step

This guide takes you from raw files to the final report and the handover
table. Follow the sections in order the first time. Later runs can skip
straight to the step you need.

Contents

1.  What you need
2.  Install the package
3.  Try the example
4.  Set up a project
5.  Prepare the input files
6.  Write config.yml
7.  Run steps 1 and 2: characterize the reference panel
8.  Curate synonyms (optional)
9.  Run step 3: score the farmer samples
10. Choose thresholds
11. Run step 4: classify the samples
12. Prepare the handover table
13. Optional tools
14. Re-running and the cache
15. Comparing two runs
16. Troubleshooting

------------------------------------------------------------------------

## 1. What you need

- R 4.3 or later. RStudio is convenient but not required.
- The DNAfingerprintR R package (section 2).
- For each study population:
  - a genotype file (DArT counts, or 0/1/2 calls)
  - a metadata file describing every sample in the genotype file
  - optionally, distances from another tool (external pipelines)
- Time: a panel of about 1,300 samples and 3,000 markers runs in a few
  minutes per step.

------------------------------------------------------------------------

## 2. Install the package

Once per computer. SNPRelate and impute come from Bioconductor, so
install those first:

``` r

install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("SNPRelate", "impute"))
remotes::install_github("gimode/DNAfingerprintR",
                        dependencies = TRUE, build_vignettes = TRUE)
```

If you have the package as a folder or a `.tar.gz` file instead:

``` r

remotes::install_local("path/to/DNAfingerprintR")
```

Check that it loads:

``` r

library(DNAfingerprintR)
```

`dependencies = TRUE` also installs the packages the app uses (shiny and
DT), and `build_vignettes = TRUE` installs this guide and the methods
article, so they open offline with:

``` r

vignette("DNAfingerprintR", package = "DNAfingerprintR")
vignette("DNAfingerprintR-methods", package = "DNAfingerprintR")
```

Building the guides needs pandoc, which comes with RStudio. Outside
RStudio, if the install stops with a pandoc error, leave out
`build_vignettes = TRUE` and read the guides on the package website
instead.

To update later, run the `install_github()` line again.

------------------------------------------------------------------------

## 3. Try the example

The package includes a simulated panel of 245 samples on 2,000 markers,
with an answer key. Running it once shows every step and output before
you use your own data.

``` r

library(DNAfingerprintR)
new_project("demo", example = TRUE)
```

This creates a `demo` folder with the example data in `data/` and a
`config.yml` already set up for it. Open `demo/demo.Rproj` in RStudio,
then follow sections 7 to 12 using `run_analysis.R`. To do the same with
buttons, run `run_app("demo")` (section 13). The suggested thresholds
for section 10 are at the top of `config.yml`.

[`example_data()`](https://gimode.github.io/DNAfingerprintR/reference/example_data.md)
gives the location of the example files, for example
`read.csv(example_data("synthetic_truth.csv"))` shows what each sample
really is.

------------------------------------------------------------------------

## 4. Set up a project

Use one project folder per study or population. Everything for that
study (settings, data and results) stays in it, and the package itself
is never written to.

``` r

library(DNAfingerprintR)
new_project("D:/projects/maize_ss")
```

This creates:

    D:/projects/maize_ss/
      maize_ss.Rproj        <- open this in RStudio to work on the project
      run_analysis.R        <- the steps, ready to run
      config.yml            <- settings for this study (section 6)
      data/                 <- put your input files here (section 5)
      output/               <- written by the pipeline

Existing files are never overwritten, so it is safe to run again on a
folder that already exists. A relative path such as
`new_project("maize_ss")` creates the folder inside the current working
directory.

### How to run anything

Open the project’s `.Rproj` file in RStudio. That sets the working
directory to the project folder, so no paths are needed. Then:

``` r

library(DNAfingerprintR)
run_pipeline()
```

In the rest of this guide, “run the pipeline” means
[`run_pipeline()`](https://gimode.github.io/DNAfingerprintR/reference/run_pipeline.md)
with the project open. Without RStudio, use
`setwd("D:/projects/maize_ss")` first. `run_analysis.R` in the project
folder lists every step in order.

------------------------------------------------------------------------

## 5. Prepare the input files

### 5.1 Genotype file

Choose one of the formats below.

**DArT counts** (`data_format: "counts"`)

- First column: `MarkerName`.
- One column per sample. The column header is the sample ID.
- Two rows per marker, one after the other: reference allele counts
  first, then alternate allele counts. Both rows carry the same marker
  name.
- Counts are whole numbers. A locus with 0 reads in both rows is treated
  as missing.

| MarkerName | S001 | S002 | S003 |
|------------|------|------|------|
| SNP00001   | 43   | 0    | 21   |
| SNP00001   | 0    | 38   | 19   |
| SNP00002   | 12   | 15   | 0    |
| SNP00002   | 10   | 0    | 27   |

DArT report files carry extra columns (AlleleID, CloneID, sequence, call
rate and so on). Remove them, so the file has `MarkerName` followed only
by sample columns.

**0/1/2 calls** (`data_format: "numeric_standard"`) or **0/2/1 calls**
(`data_format: "numeric_dart"`)

- First column: the marker name.
- One column per sample, one row per marker.
- `numeric_standard`: 0 = ref/ref, 1 = het, 2 = alt/alt.
- `numeric_dart`: 0 = ref/ref, 2 = het, 1 = alt/alt.
- Missing calls: leave the cell empty or write `NA`.
- The Allele Fraction method needs read counts, so it is skipped for
  these formats.

| MarkerName | S001 | S002 | S003 |
|------------|------|------|------|
| SNP00001   | 0    | 2    | 1    |
| SNP00002   | 1    |      | 2    |

### 5.2 Metadata file

One row per sample, reference and farmer samples together, in a CSV
file.

| Column | Required | What to put in it |
|----|----|----|
| `short_name` | yes | Sample ID, exactly as in the genotype file header |
| `reference` | yes | For reference samples: the variety name. For farmer samples: `None` |
| `material_class` | no | For reference samples: the material type, e.g. `inbred`, `hybrid`, `OPV`. Leave blank for farmer samples |
| `source` | no | For farmer samples: where the sample came from, e.g. `Seed company`, `Agro-dealer` |
| `purported_variety` | no | For farmer samples: the variety it was sold or reported as |

Example:

| short_name | reference | material_class | source       | purported_variety |
|------------|-----------|----------------|--------------|-------------------|
| S001       | LONGE5    | OPV            |              |                   |
| S002       | LONGE5    | OPV            |              |                   |
| S003       | UH5051    | hybrid         |              |                   |
| S101       | None      |                | Seed company | LONGE5            |
| S102       | None      |                | Local market | UH5051            |

Rules:

- Every sample in the genotype file needs a row. Rows for samples that
  are not in the genotype file are ignored.
- Sample IDs must be unique.
- Farmer samples must have `None` in the reference column. A blank cell
  is read as a variety with an empty name.
- Replicates of a reference variety share the same variety name.
- Extra columns are allowed and ignored.
- The example metadata is a complete example and can be used as a
  template: `example_data("synthetic_metadata.csv")`.

What the optional columns are used for:

- `material_class`: the dendrogram explorer cuts the tree at a different
  height for each class, and the handover table reports the type of each
  assigned variety.
- `source` and `purported_variety`: the label check in the threshold
  table (section 10). It runs only when both columns exist and
  `trusted_sources` is set in config.yml.

If your columns have other names, you do not need to rename them. Map
them in config.yml (section 6):

``` yaml
metadata_columns:
  sample_id:         "Sample_ID"
  reference:         "variety_code"
  material_class:    "cross_type"
  source:            "seller"
  purported_variety: "claimed_variety"
```

Replicate grouping. By default replicates are grouped by the `reference`
column. If you keep a cleaned variety name in another column (for
example `reference` holds `150128 BAZOOKA` and `reference_original`
holds `BAZOOKA`), set `ref_names_with_reps: "reference_original"`. The
`reference` column still decides which samples are references, so farmer
samples need `None` there.

### 5.3 External distance files (optional)

Use these to add distances computed by another tool as extra methods.

- File name: `external_<name>.csv`. The pipeline is named `<name>`, so
  `external_maize_DAP.csv` becomes the pipeline `maize_DAP`.
- Columns:
  - `short_name_sample`: farmer sample ID
  - `short_name_reference`: reference sample ID
  - one distance column, named `distance` or ending in `_score`
- Values must be distances: 0 means identical, larger means more
  different.
- Include one row for every farmer-reference pair.
- Reference-reference pairs are optional. When present they fill in the
  separation and mixture columns for that pipeline.

### 5.4 Before you continue

Genotype file has `MarkerName` followed only by sample columns

Every sample ID in the genotype header is in the metadata

IDs match exactly (watch for leading zeros removed by Excel)

Farmer samples have `None` as their reference

External file names start with `external_`

------------------------------------------------------------------------

## 6. Write config.yml

1.  Open `config.yml` in the project folder.
    [`new_project()`](https://gimode.github.io/DNAfingerprintR/reference/new_project.md)
    created it from the template.
2.  Edit the sections below. Everything else can stay at its default for
    a first run.

``` yaml
run_mode: "curation_only"
force_recalculate: false

metadata_file:    "data/metadata.csv"
input_file:       "data/counts.csv"
output_dir:       "output"
external_pattern: "data/external_*.csv"

data_format: "counts"
pipelines: ["Nei", "Allele_Fraction", "IBS", "maize_DAP"]

thresholds:            # leave empty for now

ref_names_with_reps: "reference"

curation:
  decision_file: "data/Synonym_Decisions.csv"
```

What each setting does:

| Setting | Meaning |
|----|----|
| `run_mode` | `curation_only` runs steps 1-2 and stops; `full` runs everything; `assignment_only` runs steps 3-4 |
| `force_recalculate` | `true` reruns every step even if outputs exist (section 14) |
| `metadata_file`, `input_file` | paths to your files, relative to the project folder |
| `output_dir` | where results go, inside the project folder |
| `external_pattern` | where to look for external distance files |
| `data_format` | `counts`, `numeric_standard` or `numeric_dart` |
| `pipelines` | methods to use: `Nei`, `Allele_Fraction`, `IBS`, and any external names |
| `thresholds` | one value per pipeline, filled in at section 10 |
| `ref_names_with_reps` | metadata column that groups reference replicates |
| `metadata_columns` | your column names, if they differ from the standard ones |
| `initial_synonym_threshold` | Nei distance at which references are proposed as synonyms (default 0.01) |
| `curation: decision_file` | your synonym decisions (section 8); the file does not need to exist yet |

The QC settings (`qc_call_rate`, `qc_sweep_sample`, `qc_maf`) and the
sections below them are explained in the template.

------------------------------------------------------------------------

## 7. Run steps 1 and 2: characterize the reference panel

1.  Check `run_mode: "curation_only"` in config.yml.

2.  Run the pipeline:

    ``` r

    library(DNAfingerprintR)
    run_pipeline()
    ```

3.  The run ends with:

        -> Curation complete. Pipeline stopped as requested via run_mode: 'curation_only'.

What to look at in the console:

- `QC complete. Samples: ... | Markers: ...`: how many survived QC.
- `... reference samples across ... named varieties and ... bins`.
- One line per method from step 2, e.g.
  `Nei: 169 testable samples, 96.4% correct at bin level`. This is how
  often a reference replicate is matched to its own variety when hidden
  from the panel. Values well below 90% point to a weak or messy
  reference panel.

What to look at in
`output/<population>/01_Reference_Characterization_Output/`:

| File | What to check |
|----|----|
| `Plot_QC_Attrition.pdf`, `QC_Attrition_Steps.csv` | how many markers and samples QC removed, and which filter removed them |
| `Plot_QC_Sample_CallRate.pdf` | call rate per sample, kept vs dropped |
| `Sample_QC_Metrics.csv` | call rate, depth and QC flag for every sample |
| `All_Reference_Dendrogram.pdf` | do replicates of each variety cluster together? |
| `Synonym_Candidates.csv` | proposed merges and splits, with a verdict (section 8) |
| `Reference_Set_Lookup_Table.csv` | each variety name and the bin it belongs to |
| `Reference_Signatures.csv` | per bin: spread, distance to the nearest bin, `Reference_Quality_Class` |
| `Diagnostic_Distribution_<method>.pdf` | within-variety distances should be low and tight, between-variety distances high |
| `Plot_Panel_Quality_<method>.pdf` | bins near the diagonal cannot support confident calls |

`Reference_Quality_Class`:

- Resolvable: well separated from its nearest bin.
- Marginal: close to another bin; calls to it are less certain.
- Unresolvable: overlaps another bin; calls to it are flagged in the
  final report.

What to look at in `02_Threshold_Validation_Output/`:

| File | What it shows |
|----|----|
| `Threshold_Suggestions.csv` | candidate thresholds from the reference panel |
| `Plot_Threshold_Calibration.pdf` | false negative and false positive rates across thresholds |
| `LOO_Validation_Detail.csv` | the best match for every hidden replicate |

------------------------------------------------------------------------

## 8. Curate synonyms (optional)

Do this when two variety names turn out to be the same material, or a
reference accession looks contaminated.

1.  Open `01_Reference_Characterization_Output/Synonym_Candidates.csv`.
2.  For each row read:
    - `Proposal_Type`: MERGE (two names, one variety) or SPLIT (one
      name, scattered samples)
    - `candidate_synonym` and `proposed_representative`
    - `Verdict`, from `STRONG` to `DISTINCT - do not merge`, with
      `UNRESOLVED` when there are too few samples
    - supporting columns: `separability_auc` (near 0.5 =
      indistinguishable), `bootstrap_support`, `R_consensus` (near 1 =
      as far apart as different varieties)
3.  Fill in `Breeder_Decision` with `MERGE` or `KEEP`. Leave it blank to
    accept the cut-height proposal for that row.
4.  Save the file to the path in `curation: decision_file`.
5.  Set `force_recalculate: true` and run the pipeline again.
6.  Check that `Reference_Set_Lookup_Table.csv` now shows the grouping
    you want. Then set `force_recalculate: false`.

Notes:

- `KEEP` keeps the variety as its own bin. `MERGE` moves it into the
  representative’s bin. Chains (A into B, B into C) are followed.
- Use breeder names only. Labels such as `LONGE5 var a` create bins that
  external pipelines cannot match.
- Do not edit `Reference_Set_Lookup_Table.csv` by hand. Step 1 rewrites
  it.

------------------------------------------------------------------------

## 9. Run step 3: score the farmer samples

1.  Set `run_mode: "full"` in config.yml.

2.  Run the pipeline.

3.  Steps 1 and 2 are skipped (`[CACHED]`). Step 3 measures every farmer
    sample against every reference bin, then the run stops with:

        PIPELINE PAUSED: thresholds needed for Nei, Allele_Fraction, maize_DAP

This pause is expected. It happens once, the first time you run step 3.

------------------------------------------------------------------------

## 10. Choose thresholds

A threshold is the largest distance at which a farmer sample still
counts as a match to a reference bin. Each method has its own scale, so
each needs its own value.

1.  Open `03_Score_Calculation_Output/Threshold_Decision_Table.csv`.
    Each row is a candidate threshold for one pipeline:

    | Column | Meaning |
    |----|----|
    | `pipeline` | the method |
    | `candidate` | where the value comes from (null FPR, step 2, or the current config) |
    | `threshold` | the value |
    | `null_fpr` | share of unrelated sample-variety pairs that fall under this distance: the false-positive rate you accept |
    | `farmer_pass` | share of farmer samples that would pass |
    | `bin_pass_sd` | how unevenly the threshold treats the varieties; large means it favours some varieties |
    | `youden_J` | agreement with the purported variety of trusted sources (only with `trusted_sources` set); higher is better |

2.  Open `Plot_Threshold_Decision.pdf`. Black is the distribution of
    farmer best-match distances, red is the distribution for unrelated
    pairs. A good threshold sits where the black has cleared the red.

3.  Pick one false-positive rate and use it for every method, so the
    methods vote on equal terms. 2-3% is a reasonable range.

4.  Copy the value for that rate into config.yml, one line per pipeline:

    ``` yaml
    thresholds:
      Allele_Fraction: 0.1046
      Nei:             0.046
      maize_DAP:       0.0842
    ```

Notes:

- Every pipeline in `pipelines:` needs a value, or the run pauses again.
- Keywords are also accepted instead of a number: `median`,
  `permissive`, `calibrated`, `per_variety`. A number from the table is
  preferred, since its false-positive rate is known.
- The same folder also has `Threshold_Decision_Sheet.csv` (the step 2
  view) and `Farmer_vs_Reference_Distributions.pdf`.
- The label check needs `trusted_sources` under `threshold_support:` in
  config.yml, for example `trusted_sources: ["Seed company"]`. Pick
  sources you trust before looking at the agreement rates.

------------------------------------------------------------------------

## 11. Run step 4: classify the samples

1.  Run the pipeline again.
2.  The console shows `>>> Thresholds found: running step 4 <<<` and
    ends with `>>> PIPELINE COMPLETED SUCCESSFULLY <<<`.

Outputs in `04_Classification_Output/`:

| File | Contents |
|----|----|
| `Final_Comprehensive_Report.csv` | one row per farmer sample, all columns |
| `Summary_Pipeline_Metrics.csv` | pass and agreement rates per method |
| `Plot_Consensus_Tiers.png` | samples per category |
| `Plot_Sample_States.png` | samples per state and confidence |
| `Plot_Pipeline_Assignment_Metrics.png` | per-method summary |
| `Dendrogram_Tier_<n>.pdf` | farmer samples with their references, by tier |

Key columns in the final report:

| Column | Meaning |
|----|----|
| `Consensus_Label` | the assigned variety bin; `None` when the methods do not agree |
| `Tier`, `Category` | how strong the call is (table below) |
| `Label_<method>`, `Score_<method>`, `Pass_<method>` | each method’s best bin, distance and whether it passed |
| `Separation` | 0-1; how clearly the best bin beats the next best |
| `Second_Component_Label`, `Second_Component_Share` | the next-best bin and its estimated share if the sample were a mixture |
| `Match_Quality` | 0-1; 1 = as close as a replicate, 0 = as far as an unrelated variety |
| `Adjusted_Ho`, `Diversity_Excess` | within-sample diversity, and its excess over the assigned variety |
| `QC_Flag` | technical quality of the sample |
| `Sample_State`, `Confidence`, `Downgrade_Reason` | the interpretation, and why a call was held back |

| Tier | Category | Meaning |
|----|----|----|
| 1 | Clear Match | all methods agree and pass |
| 1 | Clear Match (Weak) | all agree, at least one fails its threshold |
| 2 | Predominant Match (and Weak) | a majority agrees |
| 3 | Likely Novel (and Weak) | methods agree, but every one is beyond threshold: probably a variety not in the panel |
| 4 | Complex Mixture | no majority, most methods pass |
| 4 | Unassignable | no majority, most methods fail |

Check before moving on:

- Are the tier counts plausible for your study?
- In `Summary_Pipeline_Metrics.csv`, does any method pass almost nothing
  (threshold too tight) or almost everything (too loose)?

------------------------------------------------------------------------

## 12. Prepare the handover table

The handover turns the 92-column report into a short table for analysts,
with a codebook. It reads the pipeline outputs and writes only to
`05_Handover_Output/`.

``` r

run_handover()
```

Other options:

``` r

run_handover(scenarios_only = TRUE)     # only the drop-one table
run_handover(drop_pipelines = "IBS")    # re-derive without one method
```

Outputs:

| File | Contents |
|----|----|
| `Variety_Assignment_ForAnalysis.csv` | one row per farmer sample, 24 columns with three methods |
| `Variety_Assignment_Codebook.csv` | the meaning of every column |
| `Variety_Assignment_RunConstants.csv` | thresholds, methods kept, version, date |
| `Sensitivity_DropOnePipeline.csv` | tier counts with each method dropped |
| `Relationships_*.csv` and plots | how tiers relate to QC, scores and reference type |
| `Threshold_Candidates.csv`, `Plot_Threshold_Selection.pdf` | candidate thresholds on one scale |

The handover stops with an error if a consensus label is not a bin in
`Reference_Set_Lookup_Table.csv`. This usually means the lookup table
was edited by hand; use the decision file instead (section 8).

Metadata columns such as `source` are not added to the handover table.
Join them from your metadata on `Farmer_Sample_ID` if you need them, and
read the IDs as text.

------------------------------------------------------------------------

## 13. Optional tools

**The app**

- A point-and-click version of sections 6 to 12. Needs two more
  packages, once per computer:

  ``` r

  install.packages(c("shiny", "DT"))
  ```

- Open it from the project folder (or give the folder):

  ``` r

  run_app()                            # the current project
  run_app("D:/projects/maize_ss")      # another project
  ```

- The tabs follow the steps:

  1.  **Project**: open a project, or create an empty or example one;
      shows which steps have outputs.
  2.  **Data and settings**: pick the genotype and metadata files, the
      format, the methods and the metadata columns. The checks table
      flags problems before you run anything. *Save settings* writes
      them to `config.yml`.
  3.  **Curation**: runs steps 1-2 and lists the synonym candidates.
      Double-click a `Breeder_Decision` cell, type MERGE or KEEP, save,
      and run steps 1-2 again to apply them.
  4.  **Thresholds**: runs step 3, then plots each method’s farmer
      best-match distances (black) against unrelated pairs (red). Move
      the false-positive slider, adjust any value, and *Save
      thresholds*.
  5.  **Results**: runs step 4 and the handover, with counts by category
      and downloads of the final report, handover table and codebook.

- Every button runs its step again from scratch; the cache and
  `run_mode` apply only to
  [`run_pipeline()`](https://gimode.github.io/DNAfingerprintR/reference/run_pipeline.md).

- Everything is saved in `config.yml` and `output/`, so you can switch
  between the app and the console at any point. Comments in `config.yml`
  are kept.

- The output of each run is under *Log of the last run* at the bottom of
  the page.

**Dendrogram explorer**

- Proposes synonym decisions with a separate cut height for each
  `material_class`.

- Run after step 1:

  ``` r

  explore_reference_dendrogram()
  ```

- In an interactive session you can adjust heights (`hybrid 0.06`), plot
  (`plot`), write (`w`) or quit (`q`).

- Writes `Curation_Explorer_Output/Synonym_Decisions_proposed.csv`.
  Review it, then copy it to your decision file path to use it.

**Post-hoc thresholds**

- Rebuilds the threshold table for a finished or archived run, without
  running the pipeline.

  ``` r

  posthoc_thresholds()                                  # the project's own run
  posthoc_thresholds(output_dir = "output_archived")    # another run
  posthoc_thresholds(target_fpr = 0.02)                 # another false-positive rate
  ```

------------------------------------------------------------------------

## 14. Re-running and the cache

Each step is skipped when its outputs already exist in `output_dir`,
unless the outputs came from a different pipeline version. The pipeline
does not check whether your input files changed.

| You changed | What to do |
|----|----|
| a threshold | run again; only step 4 reruns |
| the decision file, QC or curation settings | `force_recalculate: true`, run, then set it back to `false` |
| the genotype or metadata file | `force_recalculate: true` |
| the `pipelines` list | `force_recalculate: true` |
| nothing, but want a clean run | use a new `output_dir` |

Leaving `force_recalculate: true` makes every run start from step 1.

------------------------------------------------------------------------

## 15. Comparing two runs

To check a rerun against an earlier one, cell by cell:

``` r

compare_runs("D:/projects/old_run/output", "output")
```

- Every CSV found in both folders is compared. Numbers count as equal
  when they differ by less than 1e-9 (`tolerance =` changes this).
- Each file is reported as `same` or `DIFF`, with the first difference.
- Files edited by hand after the run (rounded numbers, added columns)
  show as different; compare those columns separately.

------------------------------------------------------------------------

## 16. Troubleshooting

| Message or symptom | Cause and fix |
|----|----|
| `No config.yml in the working directory` | open the project’s `.Rproj` file, or use [`setwd()`](https://rdrr.io/r/base/getwd.html) |
| `could not find function "run_pipeline"` | run [`library(DNAfingerprintR)`](https://gimode.github.io/DNAfingerprintR) first |
| `there is no package called ...` during installation | install it, then repeat section 2 |
| `Metadata file missing.` / `Input file missing.` | check the paths in config.yml |
| `duplicated 'short_name' values in metadata` | sample IDs must be unique |
| `Column '...' specified in config for 'ref_names_with_reps' not found` | the grouping column name does not match the metadata |
| far more reference samples than expected | farmer samples have a blank reference; use `None` |
| pauses again after thresholds were entered | a pipeline still has no value; the message names it |
| an external pipeline is missing from the results | its name is not in `pipelines:`, or `external_pattern` does not match the file |
| `label check: metadata has no 'source' ... column` | add the column or map it under `metadata_columns` |
| a method passes almost no samples | threshold on the wrong scale; recheck the decision table |
| sample IDs lose leading zeros in your own analysis | read them as text, e.g. `colClasses = c(Farmer_Sample_ID = "character")` |
