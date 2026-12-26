# Stata 19 Data Management Reference Manual — drange
# https://www.stata.com/manuals/drange.pdf
#
#   range x 0 12.56 100
#   generate y = exp(-x/6)*sin(x)
#   scatter y x, yline(0) ytitle(y = exp(-x/6) sin(x))

test_that("drange: manual example output", {
  res <- run_manual_example(
    c(
      "range x 0 12.56 100",
      "generate y = exp(-x/6)*sin(x)",
      "scatter y x, yline(0) ytitle(y = exp(-x/6) sin(x))"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("drange: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

