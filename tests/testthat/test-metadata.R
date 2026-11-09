test_that("metadata columns can be mapped to the standard names", {
  f <- tempfile(fileext = ".csv")
  write.csv(data.frame(Sample.ID = c("001", "002"), variety = c("X", "None"),
                       claimed = c("", "X"), reference = c("junk", "junk")),
            f, row.names = FALSE)
  m <- consensuspipeline:::read_metadata(
    f, list(sample_id = "Sample.ID", reference = "variety", purported_variety = "claimed"))
  expect_equal(m$short_name, c("001", "002"))      # leading zeros kept
  expect_equal(m$reference, c("X", "None"))
  expect_equal(m$purported_variety, c("", "X"))
  expect_true("reference_unmapped" %in% names(m))
})

test_that("the example metadata has the standard columns", {
  m <- read.csv(example_data("synthetic_metadata.csv"))
  expect_equal(names(m), c("short_name", "reference", "material_class", "source",
                           "purported_variety"))
})
