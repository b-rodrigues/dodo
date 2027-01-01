# Stata 19 Multiple-Imputation Reference Manual — mi export ice
# https://www.stata.com/manuals/mimiexportice.pdf

test_that("mi export ice converts miproto.dta to exact Royston ice format", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi export ice",
      'save "ice_out.dta", replace'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  out <- haven::read_dta(file.path(res$workdir, "ice_out.dta"))
  expect_equal(nrow(out), 6L)
  expect_true(all(c("a", "b", "c", "_mj", "_mi") %in% names(out)))
  expect_equal(as.numeric(out$`_mj`), c(0, 0, 1, 1, 2, 2))
  expect_equal(as.numeric(out$`_mi`), c(1, 2, 1, 2, 1, 2))
  expect_equal(as.numeric(out$b), c(2, NA, 2, 4.5, 2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$c), c(3, NA, 3, 8.5, 3, 9.5), tolerance = 1e-6)
})
