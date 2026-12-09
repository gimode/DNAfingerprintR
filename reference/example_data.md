# Folder holding the example data

The example is a simulated panel of 245 samples on 2,000 markers: 25
reference varieties (inbreds, hybrids and OPVs), farmer samples that
match a reference, varieties missing from the reference set, two-variety
mixtures, and low-quality and failed samples. `synthetic_truth.csv`
records what each sample really is.

## Usage

``` r
example_data(file = NULL)
```

## Arguments

- file:

  Optional file name within the folder.

## Value

Path to the folder, or to `file` within it.

## Details

Files: `synthetic_counts.csv` (DArT counts),
`synthetic_numeric_standard.csv` (0/1/2 calls from the same reads),
`synthetic_metadata.csv` (also a template for the metadata layout),
`external_SYN_EXT.csv` (distances from an independent marker set) and
`synthetic_truth.csv`.

## Examples

``` r
list.files(example_data())
#> [1] "external_SYN_EXT.csv"           "synthetic_counts.csv"          
#> [3] "synthetic_metadata.csv"         "synthetic_numeric_standard.csv"
#> [5] "synthetic_truth.csv"           
head(read.csv(example_data("synthetic_metadata.csv")))
#>   short_name reference material_class source purported_variety
#> 1      S0001     INB01         inbred                         
#> 2      S0002     INB01         inbred                         
#> 3      S0003     INB01         inbred                         
#> 4      S0004     INB02         inbred                         
#> 5      S0005     INB02         inbred                         
#> 6      S0006     INB02         inbred                         
```
