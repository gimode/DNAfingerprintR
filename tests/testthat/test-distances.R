# Distances on a small hand-made panel, checked against direct calculations

ref <- matrix(c(10, 0, 5, 8,
                 0, 9, 5, 0,
                 6, 6, 0, 4), nrow = 4,
              dimnames = list(paste0("m", 1:4), c("A", "B", "C")))
alt <- matrix(c( 0, 10, 5, 0,
                10,  0, 5, 7,
                 6,  6, 0, 4), nrow = 4,
              dimnames = dimnames(ref))

nei_direct <- function(i, j) {
  d  <- ref + alt
  ok <- d[, i] > 0 & d[, j] > 0
  pi <- alt[ok, i] / d[ok, i]; pj <- alt[ok, j] / d[ok, j]
  jxy <- sum(pi * pj + (1 - pi) * (1 - pj))
  jx  <- sum(pi^2 + (1 - pi)^2); jy <- sum(pj^2 + (1 - pj)^2)
  max(-log(jxy / sqrt(jx * jy)), 0)
}

test_that("Nei distance uses only loci called in both samples", {
  D <- consensuspipeline:::calc_nei_distance(ref, alt, min_overlap_frac = 0, verbose = FALSE)
  for (i in colnames(ref)) for (j in colnames(ref)) {
    if (i != j) expect_equal(D[i, j], nei_direct(i, j), tolerance = 1e-12)
  }
  expect_equal(unname(diag(D)), c(0, 0, 0))
})

test_that("allele fraction distance is the mean absolute difference over shared loci", {
  p <- consensuspipeline:::allele_fraction_matrix(ref, alt, min_depth = 1, shrink = FALSE)
  D <- consensuspipeline:::calc_af_distance(p, min_overlap_frac = 0, verbose = FALSE)
  ok <- !is.na(p[, "A"]) & !is.na(p[, "C"])
  expect_equal(D["A", "C"], mean(abs(p[ok, "A"] - p[ok, "C"])), tolerance = 1e-12)
})

test_that("shrinkage keeps a single read from giving a fraction of 0 or 1", {
  p <- consensuspipeline:::allele_fraction_matrix(matrix(0, 1, 1), matrix(1, 1, 1), shrink = TRUE)
  expect_equal(p[1, 1], 0.75)
})

test_that("IBS distance matches 1 - mean IBS over shared loci, keeping monomorphic loci", {
  geno <- rbind(A = c(0, 2, 1, 0, NA),
                B = c(0, 0, 1, 0, 2),
                C = c(2, 2, 1, 0, 2))
  colnames(geno) <- paste0("m", 1:5)
  D <- consensuspipeline:::calc_ibs_distance(geno, work_dir = tempdir(),
                                             min_overlap_frac = 0, verbose = FALSE)
  direct <- function(i, j) {
    ok <- !is.na(geno[i, ]) & !is.na(geno[j, ])
    1 - mean(1 - abs(geno[i, ok] - geno[j, ok]) / 2)
  }
  expect_equal(D["A", "B"], direct("A", "B"), tolerance = 1e-12)
  expect_equal(D["B", "C"], direct("B", "C"), tolerance = 1e-12)
})

test_that("numeric calls convert to counts with depth 2 in both codings", {
  g <- matrix(c(0, 1, 2, NA), ncol = 1, dimnames = list(paste0("m", 1:4), "S"))
  std  <- consensuspipeline:::numeric_to_synthetic_counts(g, "numeric_standard")
  expect_equal(unname(std$alt[, 1]), c(0, 1, 2, NA))
  expect_equal(unname(std$ref[, 1] + std$alt[, 1]), c(2, 2, 2, NA))
  # In DArT coding 2 = het and 1 = alt/alt
  expect_equal(unname(consensuspipeline:::numeric_to_synthetic_counts(
    matrix(c(0, 2, 1), ncol = 1), "numeric_dart")$alt[, 1]), c(0, 1, 2))
})

test_that("the diversity estimator is unbiased at low depth", {
  set.seed(1)
  p <- 0.3; d <- 3
  k <- rbinom(2e5, d, p)
  h <- 2 * k * (d - k) / (d * (d - 1))
  expect_equal(mean(h), 2 * p * (1 - p), tolerance = 0.01)
})
