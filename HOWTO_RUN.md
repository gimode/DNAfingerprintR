# How to run the pipeline

From raw DArT counts to a handover file. Everything is driven by `config.yml`
and `Run_pipeline.R`; the run pauses once, in the middle, for you to choose
thresholds.

```
Step 1  Reference characterization   ──┐
Step 2  Threshold validation          ─┴─ Phase A: curation
Step 3  Score calculation             ──┐
Step 3.5  PAUSE — you choose thresholds ├─ Phase B: assignment
Step 4  Classification & synthesis    ──┘
handover_preprocessing.R                 (separate, read-only)
```

Always run from the **project root** (`getwd()` must show
`9_version_8_universal_claude_bin_matching`). Every path in `config.yml` is
relative to it.

---

## 0. Put the inputs in place

Under `data/<crop>/<population>/`:

| File | What it is |
|---|---|
| `*_counts.csv` | DArT two-row counts |
| `*_metadata.csv` | one row per sample; needs `short_name`, `reference_original`, `is_reference`, `source`, `purpoted_variety` |
| `external_*.csv` | optional, one per external pipeline; needs `short_name_sample`, `short_name_reference`, and one `*_score` or `distance` column |
| `Synonym_Decisions.csv` | optional, created in step 2 of the curation loop below |

An external file called `external_maize_DAP.csv` becomes a pipeline named
`maize_DAP`. That name must appear in the `pipelines:` list.

---

## 1. Set up `config.yml`

The five lines that matter at the start:

```yaml
run_mode: "curation_only"        # start here, not "full"
force_recalculate: false
metadata_file: "data/maize/ss/..._metadata.csv"
input_file:    "data/maize/ss/..._counts.csv"
output_dir:    "SS_output_maize_3_pipelines_median_bin"
pipelines: ["Nei", "Allele_Fraction", "maize_DAP"]
```

Leave the `thresholds:` block blank or commented out for now.

Use a **new `output_dir` per population**. The pipeline caches on the files it
finds there, so pointing two populations at one folder mixes them.

---

## 2. Phase A — curate the reference panel

```r
source("Run_pipeline.R")
```

Runs steps 1 and 2, then stops (`run_mode: "curation_only"`).

**Read, in `01_Reference_Characterization_Output/`:**

- `All_Reference_Dendrogram.pdf` — does each breeder name form one coherent block?
- `Synonym_Candidates.csv` — proposed MERGEs and SPLITs, with bootstrap support
- `Reference_Signatures.csv` — `Reference_Quality_Class` per bin: Resolvable / Marginal / Unresolvable
- `Plot_QC_Attrition.pdf` — how many samples and loci survived QC

**Read, in `02_Threshold_Validation_Output/`:**

- `Threshold_Suggestions.csv` — candidate thresholds from the reference panel
- `Plot_Threshold_Calibration.pdf`

### The curation loop (only if you want to act on the candidates)

1. Copy `01_.../Synonym_Candidates.csv` to the path in
   `curation: decision_file:` (e.g. `data/maize/ss/Synonym_Decisions.csv`).
2. Fill in `Breeder_Decision` — `MERGE` or `KEEP` — for each row.
   **The mapping is applied for both verdicts.** So a `KEEP` row must be
   self-referential: `BAZOOKA' → BAZOOKA'`, not `BAZOOKA' → BAZOOKA`.
   See the project doc *How to edit Synonym_Decisions.csv*.
3. Set `force_recalculate: true` and re-source. Decisions override the
   cut-height proposal, so curation is reproducible.
4. Set `force_recalculate: false` again once you are happy.

> Use breeder names only. Analyst-invented variant labels (`LONGE5 var a`)
> create bins that no external pipeline can match and that fragment the
> consensus. Record dendrogram oddities as findings instead.

---

## 3. Phase B — score the farmer samples

Change one line and re-source:

```yaml
run_mode: "full"
```

```r
source("Run_pipeline.R")
```

Steps 1 and 2 are served from cache. Step 3 computes the distance from every
farmer sample to every reference bin, then the run **pauses**:

```
PIPELINE PAUSED: THRESHOLD REVIEW REQUIRED
```

This is expected, not an error.

---

## 4. Choose the thresholds

Everything you need is in `03_Score_Calculation_Output/`.

**`Threshold_Decision_Table.csv`** — one row per candidate threshold:

| Column | Read it as |
|---|---|
| `null_fpr` | share of **unrelated** sample–variety pairs that slip under this distance. This is the false-positive rate you are choosing. |
| `farmer_pass` | share of farmer samples it would pass |
| `bin_pass_sd` | unevenness across varieties. Large = the cut is selecting varieties, not match quality. |
| `youden_J` | agreement with trusted-source labels, if `trusted_sources` is configured. Higher is better. |

**`Plot_Threshold_Decision.pdf`** — black is the farmer best-match
distribution, red is the unrelated-pair null. The threshold belongs where the
black mass clears the red.

Pick **one `null_fpr` and use it for every pipeline**. `calculate_tier()`
treats the pipelines as exchangeable votes, so a common error rate is what
makes the vote meaningful. 2–3% is the working range.

Cross-checks in the same folder: `Threshold_Decision_Sheet.csv` (the step 2
reference-panel view), `Farmer_vs_Reference_Distributions.pdf`, and
`Threshold_Decision_Per_Variety.csv` (diagnostic only — `config.yml` takes one
number per pipeline).

Then type the numbers in:

```yaml
thresholds:
  Nei:             0.0460
  Allele_Fraction: 0.1046
  maize_DAP:       0.0842
```

**Every active pipeline needs a value.** A blank one used to default silently
to 0.05, which for Allele Fraction fails essentially every sample.

Numbers are preferred over the keywords (`median`, `permissive`, `calibrated`,
`per_variety`) because a number from the decision table carries a stated
false-positive rate.

To re-look at the table without running the pipeline:
`source("posthoc_thresholds.R")`.

---

## 5. Finish the run

```r
source("Run_pipeline.R")
```

The gate now passes and step 4 executes. Outputs in
`04_Classification_Output/`:

- `Final_Comprehensive_Report.csv` — the full technical result, one row per sample
- `Summary_Pipeline_Metrics.csv` — per-pipeline assignment rates
- `Plot_Consensus_Tiers.png`, `Plot_Sample_States.png`
- `Dendrogram_Tier_1/2/3.pdf`

Sanity check before going further: are the tier counts plausible, and is any
pipeline passing almost nothing (threshold too tight) or almost everything
(too loose)?

---

## 6. Handover preprocessing

Not part of the pipeline. Read-only, re-derives the consensus with the
pipeline's own `calculate_tier()`, and refuses to write if an integrity check
fails. Run from the project root:

```r
source("handover_preprocessing.R")

run_handover_preprocessing(scenarios_only = TRUE)   # sensitivity table only
run_handover_preprocessing()                        # full handover
run_handover_preprocessing(drop_pipelines = "maize_DAP")   # what if DAP is dropped
```

Outputs in `05_Handover_Output/`:

- `Variety_Assignment_ForAnalysis.csv` + `Variety_Assignment_Codebook.csv` — the economist-facing pair
- `Sensitivity_DropOnePipeline.csv` — how much the result leans on any one pipeline
- `Relationships_By_Tier.csv`, `Relationships_Tier_by_QCFlag.csv` — tier behaviour against QC and reference type
- `Threshold_Candidates.csv` — includes the farmer-distribution antimode

---

## When to force a recalculation

The cache keys on the output files present plus the stamped `PIPELINE_VERSION`.
It does **not** watch your input files.

| You changed | Set `force_recalculate: true`? |
|---|---|
| a threshold in `config.yml` | no — just re-source |
| `Synonym_Decisions.csv`, QC or curation settings | **yes** |
| the counts or metadata file | **yes** |
| the `pipelines:` list | **yes** (stale score files otherwise linger) |
| distance formulae in `R/` | no — the version stamp invalidates it for you |

Set it back to `false` afterwards, or every run recomputes from step 1.

---

## Quick troubleshooting

| Symptom | Cause |
|---|---|
| "Pipeline scripts not found in the 'R' folder" | not running from the project root |
| pauses again after you filled in thresholds | one active pipeline still has no value — the message names it |
| an external pipeline is missing from the outputs | its name is not in `pipelines:`, or `external_pattern` does not match the file |
| a pipeline passes ~0% of samples | threshold on the wrong scale; Allele Fraction is depth-invariant now and its old thresholds are far too tight |
| "Final_Comprehensive_Report.csv not found" from handover | step 4 has not run |
| sample IDs lose leading zeros in your own analysis | read them as character: `colClasses = c(Farmer_Sample_ID = "character")` |
