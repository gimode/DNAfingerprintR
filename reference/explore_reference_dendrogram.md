# Explore the reference dendrogram

Proposes synonym decisions with a separate cut height for each material
class (from the `material_class` metadata column). In an interactive
session the heights can be adjusted at a prompt. Writes
`Curation_Explorer_Output/Synonym_Decisions_proposed.csv`; copy it to
the decision file path in the config to use it in step 1.

## Usage

``` r
explore_reference_dendrogram(config = "config.yml", class_override_file = NULL)
```

## Arguments

- config:

  Path to the project's config file, or a config list.

- class_override_file:

  Optional CSV with columns `reference_variety` and `material_class`, to
  set the class of individual varieties.

## Value

Invisibly, the chosen heights, proposal and candidates.
