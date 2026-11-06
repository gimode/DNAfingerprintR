# Benchmarks

These runs are the reference point for any change to the pipeline. If a change
is not meant to alter results, the outputs of every benchmark must stay the
same.

## Datasets

| Benchmark | Input | Pipelines |
|---|---|---|
| `synthetic_counts` | DArT two-row counts | Nei, Allele Fraction, IBS, external |
| `synthetic_numeric_standard` | 0/1/2 calls | Nei, IBS, external (AF skipped) |
| `synthetic_numeric_dart` | 0/2/1 calls | Nei, IBS, external (AF skipped) |
| `maize_ss` | maize seed samples, DArT counts | Nei, Allele Fraction, external DAP |

The synthetic panel is simulated by `make_synthetic_data.R` from a fixed seed,
and all three synthetic formats come from the same underlying genotypes. It has
245 samples on 2,000 markers:

- 25 reference varieties (inbreds, hybrids and OPVs) with 1 to 5 replicates
- two varieties sold under a second name, and one sister line
- one mislabelled reference replicate
- 110 farmer samples that match a reference variety
- 24 samples from three varieties missing from the reference set
- 20 two-variety mixtures, from 50:50 to 90:10
- 8 low-quality and 4 failed samples

`synthetic_truth.csv` records what each sample really is.

The maize data is not public. To run that benchmark, copy the four input files
into `benchmarks/local/maize_ss/` (ignored by git).

## Running

From the repository root:

```
Rscript benchmarks/run_benchmark.R benchmarks/configs/synthetic_counts.yml out/synthetic_counts
Rscript benchmarks/run_all.R out benchmarks/baseline   # every benchmark, compared with a baseline
```

Each benchmark config has its thresholds fixed, so the run does not pause.
The synthetic benchmarks take about 20 seconds each and the maize one about a
minute.

## Checking a change

1. Produce the baseline from the code before the change. Two tags are
   kept: `baseline-v8` is the original version 8 code, and `baseline-2` is
   the current reference (after the label-check fix and the metadata
   changes, which altered the label-check columns and explorer outputs).

   ```
   git worktree add ../baseline baseline-2
   cd ../baseline
   Rscript benchmarks/run_benchmark.R benchmarks/configs/synthetic_counts.yml ../base_out/synthetic_counts
   ```

2. Run the same benchmark on the changed code and compare:

   ```
   Rscript benchmarks/compare_outputs.R ../base_out/synthetic_counts out/synthetic_counts
   ```

   Every CSV is compared cell by cell. The script exits with status 1 if
   anything differs.

3. For changes that should only touch comments, also run

   ```
   Rscript benchmarks/check_code_unchanged.R ../baseline .
   ```

   which parses both versions and compares them with comments removed.

4. To see how well a synthetic run did against the truth:

   ```
   Rscript benchmarks/score_against_truth.R out/synthetic_counts
   ```

## Notes

- Always compare runs made on the same machine. IBS distances come from
  SNPRelate and shift slightly between SNPRelate versions; Nei, Allele Fraction
  and external distances do not. `sessionInfo.txt` in each output folder
  records the package versions used.
- The numeric_standard and numeric_dart benchmarks should always give identical
  outputs, since they encode the same calls.
