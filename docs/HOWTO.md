# How to run the pipeline

The whole run is driven by `config.yml` and `Run_pipeline.R`. It pauses once,
after step 3, for you to choose thresholds.

```
Step 1    Reference characterization   ─┐ curation
Step 2    Threshold validation         ─┘
Step 3    Score calculation            ─┐
Step 3.5  pause: choose thresholds      │ assignment
Step 4    Classification and synthesis ─┘
tools/handover_preprocessing.R           separate, read-only
```

Always run from the project root. Relative paths in `config.yml` are read from
there.

## 1. Install packages

```r
source("tools/install_packages.R")
```

## 2. Prepare the inputs

| File | Contents |
|---|---|
| counts or genotype file | DArT two-row counts (first column `MarkerName`, a ref row then an alt row per marker), or one row per marker of 0/1/2 or 0/2/1 calls |
| metadata | one row per sample (see below) |
| `external_<name>.csv` | optional; columns `short_name_sample`, `short_name_reference` and one column named `distance` or ending in `_score` |
| decision file | optional; created during curation (section 4) |

### Metadata

One row per sample, reference and farmer samples together. The standard
column names are below; `benchmarks/synthetic/synthetic_metadata.csv` is a
complete example and can be used as a template. Extra columns are ignored.

| Column | Required | Contents | Used by |
|---|---|---|---|
| `short_name` | yes | sample ID, matching the genotype file header | every step |
| `reference` | yes | variety name for reference samples; `None` or blank for farmer samples | every step: decides which samples are references, and groups their replicates |
| `material_class` | no | material type of the reference, e.g. inbred, hybrid, OPV. Blank for farmer samples | dendrogram explorer (one cut height per class), handover (`Consensus_Reference_Type`) |
| `source` | no | where a farmer sample came from, e.g. seed company, agro-dealer, market | label check in step 3.5 |
| `purported_variety` | no | the variety a farmer sample was sold or reported as | label check in step 3.5 |

The label check runs only when `source`, `purported_variety` and
`trusted_sources` are all present.

If your file uses other names, map them in `config.yml` instead of renaming
the columns:

```yaml
metadata_columns:
  sample_id:         "sample"
  reference:         "variety"
  material_class:    "cross_type"
  source:            "seller_type"
  purported_variety: "claimed_variety"
```

To group replicates by a different column from the one that marks references
(for example a cleaned variety name), set `ref_names_with_reps` to that
column.

An external file named `external_maize_DAP.csv` becomes a pipeline called
`maize_DAP`, and that name must be listed under `pipelines:`.

## 3. Set up config.yml

Copy `config_template.yml` to `config.yml` and edit the top sections:

```yaml
run_mode: "curation_only"     # start with curation
metadata_file: "data/my_project/metadata.csv"
input_file:    "data/my_project/counts.csv"
output_dir:    "output/my_project"
data_format: "counts"
pipelines: ["Nei", "Allele_Fraction", "IBS"]
```

Leave `thresholds:` empty for now. Use a separate `output_dir` for each
population, since the pipeline reuses whatever outputs it finds there.

## 4. Curate the reference panel

```r
source("Run_pipeline.R")
```

With `run_mode: "curation_only"` this runs steps 1 and 2 and stops.

In `01_Reference_Characterization_Output/`:

- `All_Reference_Dendrogram.pdf`: does each variety name form one block?
- `Synonym_Candidates.csv`: proposed merges and splits, with the evidence
- `Reference_Signatures.csv`: `Reference_Quality_Class` per bin (Resolvable,
  Marginal or Unresolvable)
- `Plot_QC_Attrition.pdf`, `QC_Attrition_Steps.csv`: what QC removed
- `Diagnostic_Distribution_<method>.pdf`: within-variety distances should be
  low and tight, between-variety distances high, with little overlap
- `Plot_Panel_Quality_<method>.pdf`: within-bin spread against distance to the
  nearest bin. Varieties close to the diagonal cannot support confident calls

In `02_Threshold_Validation_Output/`:

- `Threshold_Suggestions.csv`: candidate thresholds from the reference panel
- `Plot_Threshold_Calibration.pdf`: false negative and false positive rates

### Acting on the synonym candidates

1. Copy `Synonym_Candidates.csv` to the path set in `curation: decision_file`.
2. Fill in `Breeder_Decision` as `MERGE` or `KEEP` for each row. The mapping is
   applied for both, so a `KEEP` row must map a variety to itself.
3. Set `force_recalculate: true` and run again. Decisions override the cut
   height, so the curation is recorded and repeatable.
4. Set `force_recalculate: false` once you are happy.

Use breeder names only. Invented labels such as `LONGE5 var a` create bins that
external pipelines cannot match.

`tools/helper_dendrogram_explorer.R` proposes decisions with a separate cut
height for each material class, taken from the `material_class` column. It
writes `Synonym_Decisions_proposed.csv` to `Curation_Explorer_Output/`; review
it and copy it to the decision file path to use it.

## 5. Score the farmer samples

Set `run_mode: "full"` and run again. Steps 1 and 2 are reused. Step 3 measures
every farmer sample against every reference bin, and the run pauses:

```
PIPELINE PAUSED: thresholds needed for Nei, Allele_Fraction, IBS
```

## 6. Choose thresholds

Everything is in `03_Score_Calculation_Output/`.

`Threshold_Decision_Table.csv` has one row per candidate threshold:

| Column | Meaning |
|---|---|
| `null_fpr` | share of unrelated sample-variety pairs that fall under this distance. This is the false-positive rate you are choosing |
| `farmer_pass` | share of farmer samples that pass |
| `bin_pass_sd` | spread of pass rates across varieties. A large value means the threshold favours some varieties over others |
| `youden_J` | agreement with trusted-source labels, when `trusted_sources` is set |

`Plot_Threshold_Decision.pdf` shows the farmer best-match distances in black
and the unrelated-pair distances in red. A good threshold sits where the black
clears the red.

Use the same `null_fpr` for every method, since the consensus treats the
methods as equal votes. 2-3% is a reasonable range. Then enter the values:

```yaml
thresholds:
  Nei:             0.046
  Allele_Fraction: 0.105
  IBS:             0.084
```

Every active pipeline needs a value. The keywords `median`, `permissive`,
`calibrated` and `per_variety` are also accepted, but a number from the table
comes with a known false-positive rate.

Other files in the same folder: `Threshold_Decision_Sheet.csv` (the step 2
view), `Farmer_vs_Reference_Distributions.pdf` and
`Threshold_Decision_Per_Variety.csv` (diagnostic only).

To rebuild the table for a finished or archived run, use
`tools/posthoc_thresholds.R`.

## 7. Finish the run

```r
source("Run_pipeline.R")
```

Step 4 writes to `04_Classification_Output/`:

- `Final_Comprehensive_Report.csv`: one row per farmer sample
- `Summary_Pipeline_Metrics.csv`: pass and agreement rates per method
- `Plot_Consensus_Tiers.png`, `Plot_Sample_States.png`
- `Dendrogram_Tier_<n>.pdf`

Check that the tier counts look plausible, and that no method passes almost
nothing (threshold too tight) or almost everything (too loose).

## 8. Handover

```r
source("tools/handover_preprocessing.R")
run_handover_preprocessing(scenarios_only = TRUE)      # sensitivity table only
run_handover_preprocessing()                           # full handover
run_handover_preprocessing(drop_pipelines = "IBS")     # without one method
```

Outputs in `05_Handover_Output/`:

- `Variety_Assignment_ForAnalysis.csv` and `Variety_Assignment_Codebook.csv`:
  the table for analysts and the definition of every column
- `Sensitivity_DropOnePipeline.csv`: tier counts with each method dropped
- `Relationships_*.csv`: tier behaviour against QC and reference type
- `Threshold_Candidates.csv`

The handover stops if a consensus label is not a bin in the lookup table, which
usually means `Reference_Set_Lookup_Table.csv` was edited by hand.

## When to recalculate

The pipeline skips any step whose outputs already exist, unless the outputs
came from a different pipeline version. It does not watch the input files.

| You changed | Set `force_recalculate: true`? |
|---|---|
| a threshold | no |
| the decision file, QC or curation settings | yes |
| the counts or metadata file | yes |
| the `pipelines:` list | yes |

Set it back to `false` afterwards, or every run starts from step 1.

## Troubleshooting

| Symptom | Cause |
|---|---|
| "Pipeline scripts not found in the 'R' folder" | not running from the project root |
| "Missing packages: ..." | run `source("tools/install_packages.R")` |
| pauses again after entering thresholds | a method still has no value; the message names it |
| an external pipeline is missing | its name is not in `pipelines:`, or `external_pattern` does not match the file |
| a method passes almost no samples | threshold on the wrong scale; check the decision table |
| "label check: metadata has no column ..." | set `metadata_columns` in `config.yml` |
| sample IDs lose leading zeros in your own analysis | read them as text, e.g. `colClasses = c(Farmer_Sample_ID = "character")` |
