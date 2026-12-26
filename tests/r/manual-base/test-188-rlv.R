# Stata 19 Base Reference Manual — lv
# https://www.stata.com/manuals/rlv.pdf
#
#   use "auto.dta"
#   lv mpg
#   format mpg %9.2f
#   lv mpg

test_that("lv: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "lv mpg",
      "format mpg %9.2f",
      "lv mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\s+19\\s+18\\s+21\\.5\\s+25\\s+7\\s+5\\.216359")
  expect_manual_output_match(res, "E\\s+10\\s+15\\s+21\\.5\\s+28\\s+13\\s+5\\.771728")
  expect_manual_output_match(res, "D\\s+5\\.5\\s+14\\s+22\\.25\\s+30\\.5\\s+16\\.5\\s+5\\.576303")
  expect_manual_output_match(res, "C\\s+3\\s+14\\s+24\\.5\\s+35\\s+21\\s+5\\.831039")
})

test_that("lv: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

