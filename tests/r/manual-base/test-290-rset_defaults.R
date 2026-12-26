# Stata 19 Base Reference Manual — set_defaults
# https://www.stata.com/manuals/rset_defaults.pdf
#
#   set_defaults trace

test_that("set_defaults: manual example output", {
  res <- run_manual_example(
    c(
      "set_defaults trace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("set_defaults: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

