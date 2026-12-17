# Methods

This document explains the methods behind the pipeline and the reasons
for the main design choices. The scripts keep only short comments and
refer here for detail.

## Input handling

Numeric 0/1/2 (or 0/2/1) calls are converted to two-row counts with a
depth of 2 per called locus: 2/0 for ref/ref, 1/1 for het, 0/2 for
alt/alt. Missing calls stay missing. All later steps then work on one
format, and anything that needs real read depth (the allele fraction
distance, mixture dispersion, mean depth) is skipped or reported as NA
for numeric input.

Sample, marker and variety names are always read as text. Reading them
as numbers drops leading zeros (`00042` becomes `42`) and makes IDs from
different files fail to match.

## Quality control

Marker and sample filtering use snpReady with the call rate, sample call
rate and MAF set in `config.yml`. The filters are also recomputed one at
a time on the same matrix, which shows which filter removed the markers
(`QC_Attrition_Steps.csv`), what other settings would keep
(`QC_Filter_Sensitivity.csv`), and whether the result agrees with
snpReady.

Genotypes are called from allele fractions with fixed cut-points: below
0.25 is ref/ref, above 0.75 is alt/alt, and anything between is het.

Each sample gets a QC flag from its call rate, mean depth and number of
called loci, each compared with the panel median (`qc_flags` in the
config). Using fractions of the median lets the same settings work
across crops, platforms and marker counts. Low call rate takes
precedence, as it is usually the cause of the other problems.

## Distances

All distances are computed on loci called in both samples of a pair,
without imputation. Pairs that share fewer than `min_pair_overlap` of
the retained loci get NA. Call rate tends to follow sample quality, so
any treatment of missing data that biases one method would show up as
disagreement between methods, which the consensus would read as biology.

**Nei’s standard distance.** D = -ln(I), with I = J_xy / sqrt(J_x J_y).
J_xy, J_x and J_y are all summed over the loci shared by the pair. In
practice the allele fractions of uncalled loci are set to zero and the
three sums are computed as cross-products, which restricts each sum to
the shared loci.

**Identity by state.** Computed with SNPRelate (`snpgdsIBS`) on the
un-imputed 0/1/2 matrix, as 1 minus the mean IBS over shared loci. Mean
imputation would pull every sample toward the panel mean and shrink the
distances. Loci that are monomorphic among the samples in a call are
kept (`remove.monosnp = FALSE`), so the reference matrix in step 1 and
the farmer scores in step 3 use the same loci. IBS values can shift
slightly between SNPRelate versions.

**Allele fraction distance.** d(i, j) = mean over shared loci of \|p_i -
p_j\|, where p is the alternate allele fraction. The distance lies
between 0 and 1 and does not depend on read depth. (Differencing raw
counts instead gives a large distance between two identical samples
sequenced at different depths.) Loci below `af_min_depth` are left out,
and with `af_shrinkage` the fraction is (alt + 0.5) / (depth + 1), which
keeps a single read from setting a fraction of exactly 0 or 1.

**External distances.** Any farmer-by-reference distance from another
tool can be added as a pipeline. If the file also has
reference-by-reference pairs, they are used for the separation and
mixture columns; otherwise those columns are NA for that pipeline.

For clustering and dendrograms only, NA distances are replaced with the
largest observed distance, since
[`hclust()`](https://rdrr.io/r/stats/hclust.html) cannot use NA. Samples
with too little shared data then join the tree near the root and are
never proposed as synonyms. Scores keep their NAs.

## Within-sample diversity

For a locus with depth d and k alternate reads,

    h = 2k(d - k) / (d(d - 1)),   d >= 2

is an unbiased estimate of 2p(1 - p) at any depth. The sample value
(`Adjusted_Ho`) is the mean over loci: the probability that two alleles
drawn at random from the sample differ. It ranges from 0 to 0.5. For a
single plant it is half the observed heterozygosity; for a bulk it is
the diversity of the pool. Formally it is gene diversity at the sample’s
own allele fractions.

Calling a locus het from a fixed allele fraction window instead makes
the result depend on coverage, as true hets at low depth are often seen
as homozygous. `Heterozygosity_Ho` is kept in the report as that
called-genotype statistic.

For numeric input the allele fraction is known exactly (0, 0.5 or 1), so
2p(1 - p) is used directly. This keeps both input formats on the same
0-0.5 scale.

Absolute diversity differs widely between inbreds, hybrids and OPVs, so
farmer samples are judged by `Diversity_Excess`, the excess over the
reference samples of the variety they were assigned to.

## Synonym curation

Reference varieties that cannot be told apart are grouped into bins
under one representative name. Proposals come from cutting the Nei
dendrogram at `initial_synonym_threshold`. Each proposed merge is scored
on:

1.  **Separability AUC**: the chance that a distance between the two
    varieties exceeds a distance within them (0.5 = indistinguishable, 1
    = fully separated)
2.  **Interleaving**: whether the two names alternate among the
    dendrogram tips or form two separate blocks
3.  **R**: mean distance to the proposed representative divided by mean
    distance to the nearest other group, under each metric
4.  **Bootstrap support**: share of marker resamples in which the
    proposed representative stays the nearest variety
5.  **Merge height ratio and monophyly**
6.  **Name similarity**, reported separately and never used to decide

Verdicts are assigned in a fixed order. Varieties with too few samples
get UNRESOLVED regardless of the other evidence, internally inconsistent
varieties are kept out of merges, and two inconsistent varieties that
interleave are labelled as a complex. Split proposals flag varieties
whose samples sit in separate parts of the tree, ignoring interruptions
by their own synonyms.

Breeder decisions in the decision file override the proposals, so the
final grouping is recorded and repeatable.

## Reference signatures

Each bin gets a threshold, a distance to its nearest bin and a quality
class. The raw 90th percentile of within-variety distances is not used
as a threshold: with two or three replicates it is just the worst
replicate pair, and an impure reference would get the loosest threshold
and attract unrelated samples. Instead:

1.  **Neighbour cap.** The threshold is at most `neighbour_cap_alpha`
    (0.5) times the distance to the nearest other bin.
2.  **Shrinkage.** The bin’s own spread is weighted by n / (n + k)
    against a global value, so a bin with two replicates mostly uses the
    global value.
3.  **Two-stage global value.** The median across bins of each bin’s own
    spread, so bins with many replicates do not dominate it.

`UCL_source` records which rule set each threshold.
`Reference_Quality_Class` uses the distance to the nearest bin divided
by the bin’s spread: Resolvable at `resolvable_ratio` or above, Marginal
at `marginal_ratio` or above, otherwise Unresolvable.

## Threshold validation

Each reference sample is hidden from the panel in turn and matched to
the rest, by setting the diagonal of the distance matrix to NA. Only
samples whose bin keeps another member can be matched correctly, so only
those are tested. For a threshold t, the false negative rate is the
share of correct matches with distance above t, and the false positive
rate is the share of incorrect matches at or below t.

The same run gives three constants per method: d0 (typical replicate
distance), s0 (its spread) and d_between (typical distance to an
unrelated variety). These put every method on the common match quality
scale used in step 4.

Technical replicates share extraction and plate, so these replicate
distances are on the optimistic side.

## Assignment

Farmer-by-reference distances are collapsed to one distance per bin, by
default the median over the bin’s reference samples. A single poor
replicate then cannot draw in farmer samples, and the bin is the unit
that is reported. The nearest single reference sample (1-NN) is kept in
the report as well.

## Threshold decision support

Step 3 gives the distance from every farmer sample to every bin. Only
one bin can be a sample’s variety, so the distances to all the other
bins show what an unrelated pair looks like, with no labels needed. A
threshold at the 2nd percentile of those distances accepts 2% of
unrelated pairs. Each candidate in the decision table is reported with
this rate, the share of farmer samples it passes, and how evenly it
treats the varieties. The nearest neighbouring bin is kept in the null
by default, which makes the threshold stricter.

When `trusted_sources` is set, samples from those sources are compared
with their purported variety and the agreement is reported as Youden’s
J. It is there as a check and is not used to choose the value.

## Classification

Each method votes for its best bin, and passes when the distance is
within its threshold.

| Agreement         | Pass                | Tier | Category                 |
|-------------------|---------------------|------|--------------------------|
| all methods agree | all pass            | 1    | Clear Match              |
| all agree         | some fail           | 1    | Clear Match (Weak)       |
| all agree         | all fail            | 3    | Likely Novel             |
| strict majority   | all pass            | 2    | Predominant Match        |
| strict majority   | some fail           | 2    | Predominant Match (Weak) |
| strict majority   | all fail            | 3    | Likely Novel (Weak)      |
| no majority       | more than half pass | 4    | Complex Mixture          |
| no majority       | half or fewer pass  | 4    | Unassignable             |

Agreement counts only methods that returned a call. Tier and Category
describe only agreement and threshold passing. Weak reference bins and
QC problems are reported in `Confidence`, `Downgrade_Reason` and
`Sample_State`.

**Separation.** (d2 - d1) / D, where d1 and d2 are the distances to the
best and second-best bins and D is the distance between those two bins.
It lies between 0 and 1 for every method, and dividing by D keeps a
close synonym pair from looking like a weak call.

**Match quality.** (d_between - d) / (d_between - d0), clipped to 0-1,
where 1 is as close as a replicate and 0 is as far as an unrelated
variety.

**Consensus geometry.** Separation, the runner-up bin, the
second-component share, off-axis ratio and match quality describe the
sample relative to its consensus bin, so only the methods that chose
that bin contribute. The minimum is used for separation and match
quality, so a call is only as strong as its weakest support, and the
median for the share and off-axis ratio. Without a consensus bin,
separation and the runner-up are NA, and the other columns use every
method.

**Mixture geometry.** From d1, d2 and D, the sample’s position along the
line between the two bins is x = (d1^2 - d2^2 + D^2) / (2D). The share
of the second variety is x / D, and the distance off the line,
sqrt(d1^2 - x^2), shows whether a two-variety mixture fits at all. This
is approximate, since Nei’s distance is not Euclidean.

**Unmixing (count data).** p_sample = pi p_R1 + (1 - pi) p_R2 is fitted
by least squares over loci where the two bins differ. The dispersion of
the observed fractions around the fit separates uniform heterozygous
material such as an F1 hybrid, which sits tightly on the fit, from a
physical mixture, which is overdispersed. A single bulk cannot separate
an F1 from a population at allele frequency 0.5.

**Sample states.** Checked in order: technical failure, unresolvable
reference, uniform heterozygous material, balanced mixture, predominant
variety with a minor component, likely novel, related but distinct, and
true-to-type. Technical quality comes first, since a failed sample can
look like a mixture or a novel variety. The cut-offs are under
`state_rules` in the config.
