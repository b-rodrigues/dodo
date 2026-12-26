# Stata 19 Base Reference Manual — ranksum
# https://www.stata.com/manuals/rranksum.pdf
#
#   use "fuel2.dta"
#   ranksum mpg, by(treat)
#   median mpg, by(treat) exact

test_that("ranksum: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fuel2.dta\"",
      "ranksum mpg, by(treat)",
      "median mpg, by(treat) exact"
    )
    , data = c("fuel2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Untreated\\s+12\\s+128\\s+150")
  expect_manual_output_match(res, "Treated\\s+12\\s+172\\s+150")
  expect_manual_output_match(res, "Combined\\s+24\\s+300\\s+300")
  expect_manual_output_match(res, "no\\s+7\\s+5\\s+12")
})

test_that("ranksum: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fuel2")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

