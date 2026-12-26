# Stata 19 Data Management Reference Manual — checksum
# https://www.stata.com/manuals/dchecksum.pdf
#
# Example 2 checksums a copy of auto.dta and writes the .sum file:
#   use auto
#   save auto
#   checksum auto.dta
#   checksum auto.dta, save
#   type auto.sum

test_that("checksum: manual example 2 checksum report and saved sum file", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "save auto, replace",
      "checksum auto.dta",
      "checksum auto.dta, save",
      "type auto.sum"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Checksum for auto\\.dta = 108935638, size = 12765")
  expect_manual_output_match(res, "1\\s+12765\\s+108935638")
})

test_that("checksum: R oracle validates the auto dataset fixture", {
  d <- as.data.frame(manual_auto_df())
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
  expect_true(all(c("make", "mpg", "weight") %in% names(d)))
})
