# Benchmarks (developer tools)

These runs are the reference point for any change to the pipeline. If a change
is not meant to alter results, the outputs of every benchmark must stay the
same. They complement the automated tests in `tests/`, which check a smaller
set of outputs on every change. Nothing in `dev/` is part of the installed
package.

## Datasets

| Benchmark | Input | Pipelines |
|---|---|---|
| `synthetic_counts` | DArT two-row counts | Nei, Allele Fraction, IBS, external |
| `synthetic_numeric_standard` | 0/1/2 calls | Nei, IBS, external (AF skipped) |
| `synthetic_numeric_dart` | 0/2/1 calls | Nei, IBS, external (AF skipped) |
| `maize_ss` | maize seed samples, DArT counts | Nei, Allele Fraction, external DAP |

The synthetic panel is simulated by `data-raw/make_synthetic_data.R` from a
fixed seed, and all three synthetic formats come from the same underlying
genotypes. The counts and 0/1/2 files ship with the package in
`inst/extdata/example/`; the 0/2/1 file is kept in `dev/data/`. It has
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
into `dev/local/maize_ss/` (ignored by git).

## Running

From the repository root:

```
Rscript dev/run_all.R out dev/baseline      # installs the package, runs every benchmark, compares
Rscript dev/run_benchmark.R dev/configs/synthetic_counts.yml out/synthetic_counts   # one benchmark
```

`run_benchmark.R` uses the installed package (`run_all.R` installs it from the
checkout first). For older script versions of the pipeline it copies and
sources the scripts instead, so baselines can be rebuilt from any tag.

Each benchmark config has its thresholds fixed, so the run does not pause.
The synthetic benchmarks take about 20 seconds each and the maize one about a
minute.

## Checking a change

1. Produce the baseline from the code before the change. Tagged versions:
   `baseline-v8` (original version 8 code), `baseline-2` (after the
   label-check fix and metadata changes), `baseline-3` (after the IBS locus
   fix) and `package-2.1.0` (the first package version, same outputs as
   `baseline-3`). Tags up to `baseline-3` keep their tools in `benchmarks/`.

   ```
   git worktree add ../baseline package-2.1.0
   cd ../baseline
   Rscript dev/run_all.R ../base_out
   ```

2. Run the same benchmark on the changed code and compare:

   ```
   Rscript dev/compare_outputs.R ../base_out/synthetic_counts out/synthetic_counts
   ```

   Every CSV is compared cell by cell. The script exits with status 1 if
   anything differs.

3. For changes that should only touch comments, also run

   ```
   Rscript dev/check_code_unchanged.R ../baseline .
   ```

   which parses both versions and compares them with comments removed.

4. To see how well a synthetic run did against the truth:

   ```
   Rscript dev/score_against_truth.R out/synthetic_counts
   ```

## Notes

- Always compare runs made on the same machine. IBS distances come from
  SNPRelate and shift slightly between SNPRelate versions; Nei, Allele Fraction
  and external distances do not. `sessionInfo.txt` in each output folder
  records the package versions used.
- The numeric_standard and numeric_dart benchmarks should always give identical
  outputs, since they encode the same calls.
