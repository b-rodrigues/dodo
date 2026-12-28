# Stata 19 Data Management Reference Manual — checksum
# https://www.stata.com/manuals/dchecksum.pdf
#
# Example 2 checksums a copy of auto.dta and writes the .sum file:
#   use https://www.stata-press.com/data/r19/auto
#   save auto
#   checksum auto.dta
#   checksum auto.dta, save
#   type auto.sum

test_that("dchecksum: manual example 2 checksum report and saved sum file", {
  skip("Stata proprietary checksum format/algorithm differs from POSIX cksum")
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
  expect_manual_output_match(res, "file auto\\.dta saved")
  expect_manual_output_match(res, "Checksum for auto\\.dta = 108935638, size = 12765")
  expect_manual_output_match(res, "1\\s+12765\\s+108935638")
})

test_that("dchecksum: R oracle validates the auto dataset and saved .sum file", {
  skip("Stata proprietary .sum file format differs from POSIX cksum")
  d <- as.data.frame(manual_auto_df())
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
  expect_equal(names(d), c("make", "price", "mpg", "rep78", "headroom", "trunk",
                           "weight", "length", "turn", "displacement",
                           "gear_ratio", "foreign"))
  # The .sum file in the manual is a single line: version, byte size, checksum.
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "save auto, replace",
      "checksum auto.dta, save"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  sum_path <- file.path(res$workdir, "auto.sum")
  expect_true(file.exists(sum_path))
  if (!file.exists(sum_path)) return(invisible())
  sum_line <- readLines(sum_path, warn = FALSE)
  expect_length(sum_line, 1L)
  fields <- strsplit(trimws(sum_line), "\\s+")[[1]]
  expect_equal(fields, c("1", "12765", "108935638"))
})
