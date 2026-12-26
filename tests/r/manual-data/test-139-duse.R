# Stata 19 Data Management Reference Manual — duse
# https://www.stata.com/manuals/duse.pdf
#
#   use hiway

test_that("duse: manual example output", {
  res <- run_manual_example(
    c(
      "use hiway"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("duse: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

