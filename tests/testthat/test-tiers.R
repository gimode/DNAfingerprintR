# Consensus tiers for each agreement and pass combination

tier <- function(pass, label) consensuspipeline:::calculate_tier(pass, label)

test_that("all agree", {
  expect_equal(tier(c(TRUE, TRUE, TRUE),  c("A", "A", "A"))$Category, "Clear Match")
  expect_equal(tier(c(TRUE, FALSE, TRUE), c("A", "A", "A"))$Category, "Clear Match (Weak)")
  expect_equal(tier(c(FALSE, FALSE, FALSE), c("A", "A", "A"))$Category, "Likely Novel")
})

test_that("strict majority", {
  expect_equal(tier(c(TRUE, TRUE, TRUE),   c("A", "A", "B"))$Category, "Predominant Match")
  expect_equal(tier(c(TRUE, FALSE, TRUE),  c("A", "A", "B"))$Category, "Predominant Match (Weak)")
  expect_equal(tier(c(FALSE, FALSE, FALSE), c("A", "A", "B"))$Category, "Likely Novel (Weak)")
})

test_that("no majority", {
  expect_equal(tier(c(TRUE, TRUE, FALSE),  c("A", "B", "C"))$Category, "Complex Mixture")
  expect_equal(tier(c(TRUE, FALSE, FALSE), c("A", "B", "C"))$Category, "Unassignable")
  # An even split is not more than half passing
  expect_equal(tier(c(TRUE, TRUE, FALSE, FALSE), c("A", "A", "B", "B"))$Category, "Unassignable")
  expect_equal(tier(c(TRUE, TRUE, TRUE), c("A", "B", "C"))$Consensus_Label, "None")
})

test_that("pipelines without a call do not count", {
  r <- tier(c(TRUE, TRUE, NA), c("A", "A", NA))
  expect_equal(r$Category, "Clear Match")
  expect_equal(r$N_Pipelines_Contributing, 2)
  expect_equal(tier(c(NA, NA), c(NA, NA))$Consensus_Label, "Unassigned")
})
