# Variety Assignment Pipeline — iteration 2

Pipeline version stamp: **2.0.0** (`PIPELINE_VERSION` in `R/00_distance_functions.R`)

```
config.yml                          all new settings have working defaults
Run_pipeline.R                      orchestrator
helper_dendrogram_explorer.R        standalone breeder tool (NOT sourced by the pipeline)
handover_preprocessing.R            standalone economist handover (NOT sourced by the pipeline)
R/00_distance_functions.R           NEW - every metric defined exactly once
R/01_Reference_Characterization.R
R/02_Threshold_Validation.R
R/03_Score_Calculation.R            renamed from 03_Score_Calculation_updated_hets.R
R/04_Classification_and_Synthesis.R
tests/test_distance_functions.R     97 unit tests, base R only
tests/test_integration.R            308 checks, steps 1-4 end to end, both input formats
tests/test_handover.R                61 checks, handover script against a full synthetic run
tests/stubs_bioc.R                  test-only snpReady / SNPRelate replacements
tests/make_synthetic_data.R         test-only synthetic panel generator
```

## Before your first run

1. **Set `force_recalculate: true`** for the first run. The pipeline will also
   invalidate the cache automatically because the stamped version has changed.
2. **Re-derive the Allele Fraction threshold.** It is now depth-invariant, so its
   scale is substantially lower than before. The old value of 0.25 will be far
   too permissive. Leave the `thresholds:` block blank to get the two-pass pause
   and the new `Threshold_Decision_Sheet.csv`.
3. Rename `03_Score_Calculation_updated_hets.R` out of the `R/` folder if a copy
   is still there — the source glob now picks up `00`–`99`, so two copies of the
   script-3 functions would both load.

## What changed, and why

### The three metrics disagreed for technical reasons

| Metric | Old behaviour | Direction of bias |
|---|---|---|
| Nei | `J_xy` pairwise-complete but `j_diag` was not | distances **inflated** with missingness |
| IBS | ran on snpReady mean-imputed genotypes | distances **shrunk** toward the panel mean |
| Allele Fraction | a locus missing in one sample scored 1.0; raw counts differenced | **inflated**, and depth-driven |

All three are now pairwise-complete on un-imputed data. This matters because
script 04 reads cross-pipeline disagreement as biology.

The Allele Fraction fix is the largest single change. Differencing raw counts
reduces to `|p_i - p_j|` when depths are equal — the intended quantity — but to
`|d_i - d_j| / (d_i + d_j)` when they are not. Two hom-ref samples at depths 100
and 10 scored **0.82** dissimilarity. Converting to fractions before
differencing preserves the balanced case and removes the depth term.

### Heterozygosity

Replaced by `Adjusted_Ho`, the mean of `2p(1-p)` over loci — the probability
that two randomly drawn alleles differ. **Maximum 0.5, not 1.0.**

One caveat for methods text: the quantity is formally gene diversity (expected
heterozygosity under Hardy-Weinberg at the sample's own allele fractions), not an
observed heterozygosity with a correction applied. `Heterozygosity_Ho` is the
true observed-genotype statistic and is the depth-confounded one; `Adjusted_Ho`
is its depth-invariant replacement.

The old `af ∈ [0.2, 0.8] & depth ≥ 5` rule made the statistic a function of
coverage: a true heterozygote at depth 5 has a ~6% chance of being scored
homozygous, rising to 25% at depth 3. The tests demonstrate the old rule varying
by 7% between depth 8 and depth 40 on identical genotypes, where the new
estimator varies by 0.01%.

Count and numeric input are held to the **same scale** by an explicit branch:
counts use the unbiased two-read estimator, numeric input uses the exact plug-in
`2p(1-p)`. Without that branch numeric input would sit on 0–1 while counts sat
on 0–0.5, and `diversity_tolerance` would mean two different things.

Absolute diversity is barely interpretable across maize material types, so the
column to read is **`Diversity_Excess`** — the excess over the assigned bin's own
reference distribution.

### Best-vs-next-best is measured against the assigned bin

`Separation`, `Second_Component_Label`, `Second_Component_Share`, `Offaxis_Ratio`
and `Match_Quality` all describe the sample *relative to its consensus bin*, so
only the pipelines that actually chose that bin now contribute. Previously they
pooled every pipeline, which meant a sample could be reported with a runner-up
bin that no agreeing pipeline had ever proposed, and a separation measured
against a bin pair unrelated to the assignment.

`summarise_consensus_geometry()` in script 04 (Section 3b) is the single
definition. `handover_preprocessing.R` calls the same function rather than
reimplementing it — it has to, because dropping a pipeline re-derives the
consensus, and geometry coherent with the full-pipeline consensus is not coherent
with the new one.

Only samples where the pipelines disagree are affected — every `(Weak)`
category, every Tier 2, and Tier 4. Unanimous Tier 1 is unchanged by
construction. On the four-pipeline synthetic run, 2 of 12 samples changed
runner-up bin and one Tier 4 sample correctly moved from a fabricated separation
of 0.006 to NA.

Where there is no consensus bin at all (Tier 4, `Consensus_Label` = `None` or
`Unassigned`), `Separation` and `Second_Component_Label` are NA — there is
nothing for them to be relative to. `Second_Component_Share`, `Offaxis_Ratio` and
`Match_Quality` fall back to pooling every contributing pipeline, because "how
far between two references does this sample sit" stays meaningful without an
agreed identity and the sample-state cascade needs it to recognise complex
mixtures. `Consensus_Label` tells you which regime produced any given row, so no
extra column was added. The economist-facing file blanks the share too, since a
proportion printed next to an empty runner-up bin reads as an error.

### Per-variety thresholds are now safe to deploy

A raw per-variety q90 is not. With 2–3 replicates it IS the worst observed
replicate pair, and its meaning changes with `n`. Worse, an impure reference gets
a large limit, hence a permissive threshold, and becomes an attractor — on your
maize panel 10 of 62 varieties had a limit exceeding the distance to their own
nearest neighbour.

Three corrections: a **neighbour cap** (`≤ 0.5 ×` distance to the nearest other
bin), **shrinkage** toward a global value by `n/(n+3)`, and a **two-stage global**
(median across varieties, not a quantile of pooled pairs — 6 varieties supplied
54% of your old pooled fallback). `UCL_source` records which rule bound each
threshold. On your panel this takes the count of unsafe thresholds from 10 to 0
and leaves 34 of 62 cap-bound, which is the honest signal.

### Curation

`Synonym_Candidates.csv` scores every proposed merge on several independent
lines of evidence — separability AUC, dendrogram interleaving, the `R` ratio
under each metric, marker-bootstrap support, merge-height ratio, monophyly, and
name similarity as a prior only. Verdicts run from `STRONG` to
`DISTINCT — do not merge`, with `UNRESOLVED` when `n ≤ 2` (that gate outranks
every other line of evidence) and `UNRESOLVABLE COMPLEX` when two incoherent sets
interleave. SPLIT proposals flag fragmented accessions.

Fill in `Breeder_Decision` (MERGE / KEEP), save as `data/Synonym_Decisions.csv`,
and re-run step 1. Decisions override the cut height, which makes curation
reproducible and reviewable. The interactive `readline` sweep is retained.

### Interactive threshold selection

Unchanged in shape. `Run_pipeline.R` still halts, you still inspect and enter a
value, and re-sourcing continues. Additions: the pause writes
`Threshold_Decision_Sheet.csv` (each candidate with its FNR, FPR and farmer pass
rate), the distribution plot marks the calibrated candidates, and two new
keywords are accepted — `calibrated` and `per_variety`.

**One gate tightened:** every active pipeline now needs a threshold. Previously
filling in only Nei satisfied the check and the rest silently defaulted to 0.05
— which for Allele Fraction meant failing nearly every sample and quietly
pushing the consensus into Tiers 3 and 4.

### QC attrition is now reported per filter stage

`Plot_QC_Attrition.pdf` is unchanged. Three new outputs sit beside it:

| Output | What it answers |
|---|---|
| `QC_Attrition_Steps.csv` + `Plot_QC_Attrition_Steps.pdf` | which filter removed the markers — call rate or MAF |
| `QC_Filter_Sensitivity.csv` | what other call-rate / MAF settings would retain, without a re-run |
| `Plot_QC_Sample_CallRate.pdf` | per-sample call rate, kept vs dropped — shows whether the sample sweep is engaged at all |

The stages are recomputed from first principles on the same genotype matrix,
which also cross-checks snpReady: if the recomputed retention disagrees with what
snpReady returned, the discrepancy is printed rather than hidden.

### Bugs fixed

- `mean_score_to_nearest_neighbor_group` aggregated after a lexicographic
  `sample1 < sample2` filter, so a group pair split across `(A,B)` and `(B,A)`
  rows and each mean covered a naming-dependent subset. Now keyed with
  `pmin`/`pmax`.
- `calculate_tier()`'s label and pass vectors were matched by position across two
  independently pivoted frames. Now built by explicit column name.
- `Threshold_Used`, `Best_Match_Variety` and `Reference_Synonyms` were computed
  and then dropped before the report.
- `round(p_alt * 2)` used banker's rounding, so `p_alt = 0.25` called hom-ref
  while `0.75` called hom-alt. Replaced with symmetric cutpoints.
- `find_synonyms_interactively()` looped forever under `Rscript`, because
  `readline()` returns `""` immediately in a non-interactive session.
- `calc_sample_qc()` computed `depth > 0` without an `!is.na()` guard. Numeric
  input converts a missing genotype to NA counts, so `colSums` returned NA and
  **every QC flag came back "OK"**. Caught by the integration test.
- Shrinkage used `ifelse()` with a scalar condition, which returns a result the
  length of the condition — collapsing the whole column to one recycled value so
  every bin got an identical threshold. Caught by the integration test.
- **`hclust()` crashed with "NA/NaN/Inf in foreign function call (arg 10)"** when
  the overlap floor blanked any pair in the reference matrix. `as_hclust_safe_dist()`
  in `R/00_distance_functions.R` now substitutes the largest observed distance for
  clustering and plotting only — so unresolvable pairs attach near the root and are
  visible, while the SCORES keep their NAs and simply do not contribute. Used at all
  four `hclust` call sites (script 01 twice, script 04, the helper).
- **Numeric-looking sample IDs were destroyed by `read.csv()`.** A column of
  purely numeric names such as `6865` came back as `<integer>`, so a join against
  the same IDs held as `<character>` failed outright
  (`Can't join x$Sample_ID with y$Sample_ID`). Worse and quieter: `read.csv(row.names = 1)`
  type-converts the row-name column too, so `00042` in a genotype or distance
  matrix silently became `42` and no longer matched anything — surfacing much
  later as `subscript out of bounds`. `read_csv_ids_as_character()` and
  `read_matrix_ids_as_character()` in `R/00_distance_functions.R` now force every
  known identifier column to character at read time. Note: if you open
  `Final_Comprehensive_Report.csv` yourself with plain `read.csv()`, the IDs will
  type-convert again — use `read_csv_ids_as_character()` or
  `colClasses = c(Farmer_Sample_ID = "character")`.
- `999` robustness sentinel replaced with `NA`.
- `calculate_robustness()` re-read the entire intermediate matrix once per sample
  per pipeline; matrices are now read once.
- A variety interleaved with its own genuine synonym was proposed as a
  fragmented accession. Split detection is now bin-aware.

### External pipelines

Unchanged: `data/external_*.csv` is ingested exactly as before, participates in
the consensus, and now also gets bin-level scores. A reference-by-reference
block is **harvested if present** in the same file and its absence is not an
error — the separation, share and off-axis columns are simply NA for that
pipeline. An optional `data/external_<name>_reference.csv` is the other route
when you have one.

### Plot appearance

Every existing plot keeps its current styling (`theme_bw`, Okabe-Ito fills,
Dark2 for variety identity, red dashed thresholds, the same dendrogram
dimensions and margins). New plots follow the same conventions.

## Handing the output to economists

`handover_preprocessing.R` is **read-only over the pipeline's outputs**. It never
writes into `results/`, never re-runs a distance calculation, and never changes a
threshold. Everything it produces lands in `results/05_Handover/`.

```r
source("handover_preprocessing.R")

# 1. What does dropping each pipeline do? Writes only the sensitivity table.
run_handover_preprocessing(scenarios_only = TRUE)

# 2. Full handover, all pipelines retained.
run_handover_preprocessing()

# 3. Full handover with DAP dropped and the consensus re-derived without it.
run_handover_preprocessing(drop_pipelines = "DAP")
```

| Output | What it is |
|---|---|
| `Variety_Assignment_ForAnalysis.csv` | the handover file — 27 columns with 4 pipelines |
| `Variety_Assignment_Codebook.csv` | one row per column: meaning, type, range, caveat |
| `Variety_Assignment_RunConstants.csv` | thresholds, consensus rule, pipelines retained, version |
| `Sensitivity_DropOnePipeline.csv` + plot | tier counts under every drop-one scenario, both consensus rules |
| `Threshold_Candidates.csv` + `Plot_Threshold_Selection.pdf` | all five candidate thresholds on one bin-level scale, with the one actually applied marked |
| `Relationships_*.csv` + 3 plots | correlations, which variables separate the tiers (Kruskal ε²), tier crosstabs |
| `Dendrogram_Tier_<n>_<scenario>.pdf` | per-tier dendrograms reflecting the drop |

Three points worth knowing before you send the file out:

- **The trio `Best_Next_Gap` / `Next_Best_Label` / `Next_Best_Proportion`** is
  `Separation` / `Second_Component_Label` / `Second_Component_Share` renamed for a
  non-specialist audience. The consensus-coherent restriction behind them now
  lives in the pipeline (script 04, Section 3b); this script calls that function
  with the re-derived consensus and holds no statistical logic of its own. All
  three are NA when there is no consensus bin.
- **`Score_<p>` columns are not comparable across pipelines** — different metrics,
  different scales. The codebook says so on every one of them.
- `Tier_Rank` and `Category_Rank` are deliberately absent.

## Running the tests

```bash
Rscript tests/test_distance_functions.R      # 97 unit tests, base R only
Rscript tests/test_integration.R             # 308 checks, needs tidyverse + dendextend
Rscript tests/test_handover.R                #  61 checks, builds a full run then hands it over
PIPELINE_TEST_DIR=/tmp/ptest Rscript tests/test_integration.R   # keep outputs
```

The integration test stubs snpReady and SNPRelate, so it runs without
Bioconductor. It exercises both `counts` and `numeric_standard`, an external
pipeline with no reference block, the `per_variety` / `calibrated` / `median`
threshold modes, and the breeder decision file.

One caveat about the synthetic panel: its 50/50 mixtures are exact
allele-frequency blends with no plant-sampling variance, which is mathematically
identical to a uniform F1 population. The pipeline classifies them as
`Uniform het material` on count input and `Balanced mixture` on numeric input
(where dispersion is unavailable). Both are correct given the information
present — it is the documented limit of a single pooled sample, not a defect.
