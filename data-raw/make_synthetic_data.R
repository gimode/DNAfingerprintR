# ==============================================================================
# Title:       Synthetic example panel
# Author:      Davis Gimode
# Description: This script simulates one set of genotypes and writes it in every
#              input format the pipeline accepts, with a truth table. It
#              produces the example data shipped in inst/extdata/example/.
# ==============================================================================
#
#   Rscript data-raw/make_synthetic_data.R
#
# Output (inst/extdata/example/, except the 0/2/1 file, which goes to dev/data/
# for the benchmarks):
#   synthetic_counts.csv            DArT-style two-row counts (ref row, then alt row)
#   synthetic_numeric_standard.csv  0/1/2 calls (0 = ref hom, 1 = het, 2 = alt hom)
#   synthetic_numeric_dart.csv      0/2/1 calls (0 = ref hom, 2 = het, 1 = alt hom)
#   synthetic_metadata.csv          sample metadata
#   external_SYN_EXT.csv            distances from an independent marker set
#   synthetic_truth.csv             what each sample really is
#
# Base R only, fixed seed, so the files are identical on every machine.

args     <- commandArgs(trailingOnly = TRUE)
out_dir  <- if (length(args) >= 1) args[1] else file.path("inst", "extdata", "example")
dart_dir <- if (length(args) >= 2) args[2] else file.path("dev", "data")
dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(dart_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20261106)

n_snp     <- 2000   # markers on the main panel
n_ext     <- 400    # markers seen only by the "external" platform
n_family  <- 4      # genetic groups that give the panel some structure
fst       <- 0.20   # differentiation of each group from the base population
seq_error <- 0.005


# ---- 1. Allele frequencies --------------------------------------------------

n_all  <- n_snp + n_ext
p_base <- pmin(pmax(rbeta(n_all, 0.6, 0.6), 0.05), 0.95)

# Balding-Nichols draw for each group
fam_p <- sapply(seq_len(n_family), function(k) {
  rbeta(n_all, p_base * (1 - fst) / fst, (1 - p_base) * (1 - fst) / fst)
})

# A few markers are monomorphic in the whole panel, so the MAF filter has
# something to remove.
mono <- sample(n_snp, round(0.04 * n_snp))
fam_p[mono, ] <- 0


# ---- 2. Varieties -----------------------------------------------------------
# Each variety is stored as its expected alternate-allele fraction per locus
# (0, 0.5 or 1 for inbreds and hybrids; a population frequency for OPVs).

make_inbred <- function(fam) {
  rbinom(n_all, 1, fam_p[, fam])
}

near_copy <- function(g, frac) {
  # Same variety under another name, or a sister line: flip a small fraction
  # of loci.
  idx <- sample(n_all, round(frac * n_all))
  g[idx] <- 1 - g[idx]
  g
}

varieties <- list()
vinfo     <- data.frame(variety = character(), material_class = character(),
                        family = integer(), in_reference = logical(),
                        stringsAsFactors = FALSE)

add_variety <- function(name, af, class, fam, in_ref = TRUE) {
  varieties[[name]] <<- af
  vinfo[nrow(vinfo) + 1, ] <<- list(name, class, fam, in_ref)
}

# Inbred lines (also used as hybrid parents)
inbreds <- list()
for (i in 1:14) inbreds[[i]] <- make_inbred(((i - 1) %% n_family) + 1)

for (i in 1:8) {
  add_variety(sprintf("INB%02d", i), inbreds[[i]], "inbred", ((i - 1) %% n_family) + 1)
}

# Two names for the same line: the pipeline should propose a merge.
add_variety("INB01B", near_copy(inbreds[[1]], 0.002), "inbred", 1)

# Sister line: close, but genuinely different.
add_variety("INB02S", near_copy(inbreds[[2]], 0.04), "inbred", 2)

# Hybrids: average of two inbred parents. Parents 9-14 are not in the reference.
hyb_parents <- list(c(1, 9), c(2, 10), c(3, 11), c(4, 12),
                    c(5, 13), c(6, 14), c(9, 12), c(10, 13))
for (h in seq_along(hyb_parents)) {
  pp <- hyb_parents[[h]]
  add_variety(sprintf("HYB%02d", h), (inbreds[[pp[1]]] + inbreds[[pp[2]]]) / 2,
              "hybrid", ((pp[1] - 1) %% n_family) + 1)
}

# Same hybrid sold under a second name.
add_variety("HYB01B", varieties[["HYB01"]], "hybrid", 1)

# Open-pollinated varieties: a population frequency, drifted from a group.
for (o in 1:6) {
  fam <- ((o - 1) %% n_family) + 1
  q   <- rbeta(n_all, fam_p[, fam] * 9 + 0.05, (1 - fam_p[, fam]) * 9 + 0.05)
  q[mono] <- 0
  add_variety(sprintf("OPV%02d", o), q, "OPV", fam)
}

# Varieties farmers grow that are missing from the reference set.
add_variety("NOV_INB", make_inbred(2), "inbred", 2, in_ref = FALSE)
add_variety("NOV_HYB", (inbreds[[11]] + inbreds[[14]]) / 2, "hybrid", 3, in_ref = FALSE)
q_nov <- rbeta(n_all, fam_p[, 4] * 9 + 0.05, (1 - fam_p[, 4]) * 9 + 0.05)
q_nov[mono] <- 0
add_variety("NOV_OPV", q_nov, "OPV", 4, in_ref = FALSE)


# ---- 3. Samples -------------------------------------------------------------
# Every sample is a bulk. Its true allele fraction is the variety fraction
# (inbred/hybrid), a binomial draw of seeds from the population (OPV), or a
# weighted blend of two varieties (mixtures).

bulk_af <- function(v, n_seeds = 30) {
  af <- varieties[[v]]
  if (vinfo$material_class[vinfo$variety == v] == "OPV") {
    af <- rbinom(n_all, 2 * n_seeds, af) / (2 * n_seeds)
  }
  af
}

samples <- list()
truth   <- data.frame(short_name = character(), sample_role = character(),
                      scenario = character(), true_variety = character(),
                      second_variety = character(), share_main = numeric(),
                      accepted_labels = character(), quality = character(),
                      stringsAsFactors = FALSE)

n_made <- 0
new_id <- function() {
  n_made <<- n_made + 1
  sprintf("S%04d", n_made)
}

add_sample <- function(af, role, scenario, v1, v2 = NA, share = 1,
                       accepted = v1, quality = "normal") {
  id <- new_id()
  samples[[id]] <<- list(af = af, quality = quality)
  truth[nrow(truth) + 1, ] <<- list(id, role, scenario, v1,
                                     ifelse(is.na(v2), "", v2), share,
                                     paste(accepted, collapse = "|"), quality)
  id
}

# Synonyms: a farmer sample of either name is correctly called by either name.
synonym_sets <- list(c("INB01", "INB01B"), c("HYB01", "HYB01B"))
accepted_for <- function(v) {
  for (s in synonym_sets) if (v %in% s) return(s)
  v
}

# --- Reference samples: 1 to 5 replicates per variety
ref_vars <- vinfo$variety[vinfo$in_reference]
n_reps   <- setNames(sample(c(2, 3, 3, 4, 5), length(ref_vars), replace = TRUE), ref_vars)
n_reps["INB08"] <- 1                       # a variety with no replicate

ref_ids <- character()
for (v in ref_vars) {
  for (r in seq_len(n_reps[[v]])) {
    ref_ids <- c(ref_ids, add_sample(bulk_af(v), "reference", "reference", v,
                                     accepted = v))
  }
}

# One reference replicate is mislabelled: labelled HYB03, actually HYB04.
mislabelled <- add_sample(bulk_af("HYB04"), "reference", "reference_mislabelled",
                          "HYB03", v2 = "HYB04", accepted = "HYB03")
ref_ids <- c(ref_ids, mislabelled)

# --- Farmer samples
farmer_ids <- character()

# Clean matches, spread across the reference varieties
for (k in 1:110) {
  v <- sample(ref_vars, 1)
  farmer_ids <- c(farmer_ids,
                  add_sample(bulk_af(v), "farmer", "match", v, accepted = accepted_for(v)))
}

# Varieties absent from the reference set
for (v in c("NOV_INB", "NOV_HYB", "NOV_OPV")) {
  for (k in 1:8) {
    farmer_ids <- c(farmer_ids,
                    add_sample(bulk_af(v), "farmer", "novel", v, accepted = "None"))
  }
}

# Two-variety mixtures at different shares
mix_shares <- c(0.5, 0.5, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9)
for (k in 1:20) {
  pair  <- sample(setdiff(ref_vars, c("INB01B", "HYB01B")), 2)
  share <- mix_shares[((k - 1) %% length(mix_shares)) + 1]
  af    <- share * bulk_af(pair[1]) + (1 - share) * bulk_af(pair[2])
  scen  <- if (share >= 0.8) "minor_contamination" else "mixture"
  farmer_ids <- c(farmer_ids,
                  add_sample(af, "farmer", scen, pair[1], v2 = pair[2], share = share,
                             accepted = accepted_for(pair[1])))
}

# Poor samples: some should survive QC with a flag, some should be dropped.
for (k in 1:8) {
  v <- sample(ref_vars, 1)
  farmer_ids <- c(farmer_ids,
                  add_sample(bulk_af(v), "farmer", "low_quality", v,
                             accepted = accepted_for(v), quality = "low"))
}
for (k in 1:4) {
  v <- sample(ref_vars, 1)
  farmer_ids <- c(farmer_ids,
                  add_sample(bulk_af(v), "farmer", "failed", v,
                             accepted = accepted_for(v), quality = "failed"))
}


# ---- 4. Read counts ---------------------------------------------------------

ids      <- names(samples)
n_sample <- length(ids)
snp_idx  <- seq_len(n_snp)

# Per-locus behaviour: depth multiplier and a dropout rate. A small set of
# markers drop out often, so the call-rate filter has something to remove.
locus_mult    <- rlnorm(n_snp, 0, 0.5)
locus_dropout <- rbeta(n_snp, 1, 30)
bad_loci      <- sample(setdiff(snp_idx, mono), round(0.05 * n_snp))
locus_dropout[bad_loci] <- runif(length(bad_loci), 0.35, 0.6)

ref_mat <- matrix(0L, n_snp, n_sample, dimnames = list(NULL, ids))
alt_mat <- ref_mat

for (j in seq_len(n_sample)) {
  s  <- samples[[ids[j]]]
  af <- s$af[snp_idx]

  mean_depth <- switch(s$quality, normal = rlnorm(1, log(25), 0.3),
                                  low    = 6,
                                  failed = 3)
  extra_drop <- switch(s$quality, normal = 0, low = 0.25, failed = 0.55)

  depth <- rnbinom(n_snp, mu = mean_depth * locus_mult, size = 3)
  drop  <- runif(n_snp) < pmin(locus_dropout + extra_drop, 0.95)
  depth[drop] <- 0L

  p_obs <- af * (1 - seq_error) + (1 - af) * seq_error
  alt   <- rbinom(n_snp, depth, p_obs)

  alt_mat[, j] <- alt
  ref_mat[, j] <- depth - alt
}

marker_names <- sprintf("SNP%05d", snp_idx)

counts <- matrix("", 2 * n_snp, n_sample)
counts[seq(1, 2 * n_snp, 2), ] <- ref_mat
counts[seq(2, 2 * n_snp, 2), ] <- alt_mat
counts_df <- data.frame(MarkerName = rep(marker_names, each = 2), counts,
                        check.names = FALSE, stringsAsFactors = FALSE)
colnames(counts_df) <- c("MarkerName", ids)
write.csv(counts_df, file.path(out_dir, "synthetic_counts.csv"),
          row.names = FALSE, quote = FALSE)


# ---- 5. Numeric calls from the same reads -----------------------------------
# Called the way a genotyping provider would: from read fractions, with a
# minimum depth, so the numeric files carry the same missingness pattern.

depth_mat <- ref_mat + alt_mat
frac      <- alt_mat / ifelse(depth_mat == 0, NA, depth_mat)
geno      <- ifelse(frac < 0.2, 0L, ifelse(frac > 0.8, 2L, 1L))
geno[depth_mat < 3] <- NA

write_numeric <- function(g, file, dir = out_dir) {
  df <- data.frame(MarkerName = marker_names, g, check.names = FALSE)
  colnames(df) <- c("MarkerName", ids)
  write.csv(df, file.path(dir, file), row.names = FALSE, quote = FALSE, na = "")
}

write_numeric(geno, "synthetic_numeric_standard.csv")

geno_dart <- geno
geno_dart[geno == 1L] <- 2L
geno_dart[geno == 2L] <- 1L
write_numeric(geno_dart, "synthetic_numeric_dart.csv", dart_dir)


# ---- 6. Metadata ------------------------------------------------------------

sources <- c("Seed company", "Agro-dealer", "Local market", "Own saved seed")

# The columns here are the standard metadata layout (see the user guide,
# vignettes/DNAfingerprintR.Rmd), so
# this file doubles as a template.
is_ref <- truth$sample_role == "reference"

meta <- data.frame(short_name = ids, stringsAsFactors = FALSE)
meta$reference      <- ifelse(is_ref, truth$true_variety, "None")
meta$material_class <- ifelse(is_ref,
                              vinfo$material_class[match(truth$true_variety, vinfo$variety)],
                              "")
meta$source         <- ifelse(is_ref, "", sample(sources, n_sample, replace = TRUE))

# What the seller said the variety was. Seed companies are right 90% of the
# time, everyone else 60%.
claimed <- vapply(seq_len(n_sample), function(i) {
  if (is_ref[i]) return("")
  correct <- runif(1) < ifelse(meta$source[i] == "Seed company", 0.9, 0.6)
  real    <- truth$true_variety[i]
  if (correct && real %in% ref_vars) real else sample(ref_vars, 1)
}, character(1))

meta$purported_variety <- claimed

write.csv(meta, file.path(out_dir, "synthetic_metadata.csv"), row.names = FALSE)


# ---- 7. External distances --------------------------------------------------
# An independent platform genotyped on its own marker set: distance is half the
# mean absolute difference in allele fraction, plus measurement noise. Written
# for farmer x reference and for reference x reference pairs.

ext_idx <- n_snp + seq_len(n_ext)
ext_af  <- sapply(ids, function(id) samples[[id]]$af[ext_idx])

ext_dist <- function(a, b) {
  d <- mean(abs(ext_af[, a] - ext_af[, b])) + rnorm(1, 0, 0.005)
  round(max(d, 0), 5)
}

ok_farmer <- farmer_ids[truth$quality[match(farmer_ids, truth$short_name)] != "failed"]

pairs <- rbind(expand.grid(a = ok_farmer, b = ref_ids, stringsAsFactors = FALSE),
               expand.grid(a = ref_ids,   b = ref_ids, stringsAsFactors = FALSE))
pairs <- pairs[pairs$a != pairs$b, ]

ext <- data.frame(
  short_name_sample    = pairs$a,
  short_name_reference = pairs$b,
  EXT_reference        = meta$reference[match(pairs$b, meta$short_name)],
  EXT_score            = mapply(ext_dist, pairs$a, pairs$b),
  stringsAsFactors = FALSE
)
write.csv(ext, file.path(out_dir, "external_SYN_EXT.csv"), row.names = FALSE)


# ---- 8. Truth table ---------------------------------------------------------

truth$material_class <- vinfo$material_class[match(truth$true_variety, vinfo$variety)]
write.csv(truth, file.path(out_dir, "synthetic_truth.csv"), row.names = FALSE)

cat("Synthetic panel written to", out_dir, "\n")
cat("  samples :", n_sample, "(", length(ref_ids), "reference,", length(farmer_ids), "farmer )\n")
cat("  markers :", n_snp, "main panel,", n_ext, "external\n")
print(table(truth$scenario))
