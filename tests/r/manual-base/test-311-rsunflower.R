# Stata 19 Base Reference Manual — sunflower
# https://www.stata.com/manuals/rsunflower.pdf
#
#   use "auto.dta"
#   sunflower mpg weight, binwid(500) petalw(2) dark(8) scheme(stcolor)

test_that("sunflower: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sunflower mpg weight, binwid(500) petalw(2) dark(8) scheme(stcolor)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "light\\s+1\\s+3\\s+1\\s+3\\s+3")
  expect_manual_output_match(res, "light\\s+1\\s+4\\s+5\\s+20\\s+20")
  expect_manual_output_match(res, "light\\s+1\\s+6\\s+1\\s+6\\s+6")
  expect_manual_output_match(res, "light\\s+1\\s+7\\s+1\\s+7\\s+7")
})

test_that("sunflower: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

