# Stata 19 Data Management Reference Manual — codebook
# https://www.stata.com/manuals/dcodebook.pdf
#
# Example 1:
#   use "educ3.dta"
#   codebook fips division, all

test_that("dcodebook: manual example 1 reports metadata, statistics, and tabulations", {
  res <- run_manual_example(
    c(
      "use \"educ3.dta\"",
      "codebook fips division, all"
    ),
    data = c("educ3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of variables:\\s+42")
  expect_manual_output_match(res, "Number of observations:\\s+956")
  expect_manual_output_match(res, "confirmed data with steve on 7/22")
  expect_manual_output_match(res, "Type:\\s+Numeric \\(long\\)")
  expect_manual_output_match(res, "Range:\\s+\\[10060,560050\\]")
  expect_manual_output_match(res, "Unique values:\\s+956\\s+Missing \\.:\\s+0/956")
  expect_manual_output_match(res, "Mean:\\s+256495")
  expect_manual_output_match(res, "Std\\. dev\\.:\\s+156998")
  expect_manual_output_match(res, "Type:\\s+Numeric \\(int\\)")
  expect_manual_output_match(res, "Unique values:\\s+9\\s+Missing \\.:\\s+4/956")
  expect_manual_output_match(res, "Unique mv codes:\\s+2\\s+Missing \\.\\*:\\s+2/956")
  expect_manual_output_match(res, "69\\s+1\\s+N\\. Eng\\.")
  expect_manual_output_match(res, "202\\s+3\\s+E\\.N\\.C\\.")
  expect_manual_output_match(res, "195\\s+9\\s+Pacific")
  expect_manual_output_match(res, "2\\s+\\.a")
})

test_that("dcodebook: R oracle validates educ3 fips and division statistics", {
  d <- manual_read_df("educ3")
  expect_equal(nrow(d), 956L)
  expect_equal(ncol(d), 42L)
  expect_equal(range(d$fips), c(10060, 560050))
  expect_equal(length(unique(d$fips)), 956L)
  expect_equal(mean(d$fips), 256495, tolerance = 1)
  expect_equal(sd(d$fips), 156998, tolerance = 1)
  expect_equal(length(unique(na.omit(d$division))), 9L)
  expect_equal(sum(is.na(d$division)), 6L)
})
