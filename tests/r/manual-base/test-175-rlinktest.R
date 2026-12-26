# Stata 19 Base Reference Manual — linktest
# https://www.stata.com/manuals/rlinktest.pdf
#
#   use "auto.dta"
#   regress mpg weight displ foreign
#   linktest
#   regress mpg weight c.weight#c.weight displ foreign
#   linktest

test_that("linktest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg weight displ foreign",
      "linktest",
      "regress mpg weight c.weight#c.weight displ foreign",
      "linktest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.71935\\s+3\\s+539\\.906448\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+823\\.740114\\s+70\\s+11\\.7677159\\s+R-squared\\s+=\\s+0\\.6629")
  expect_manual_output_match(res, "weight\\s+-\\.0067745\\s+\\.0011665\\s+-5\\.81\\s+0\\.000\\s+-\\.0091011\\s+-\\.0044479")
  expect_manual_output_match(res, "displacement\\s+\\.0019286\\s+\\.0100701\\s+0\\.19\\s+0\\.849\\s+-\\.0181556\\s+\\.0220129")
})

test_that("linktest: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

