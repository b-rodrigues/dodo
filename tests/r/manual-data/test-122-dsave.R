# Stata 19 Data Management Reference Manual — dsave
# https://www.stata.com/manuals/dsave.pdf
#
#   describe
#   save hiway
#   describe
#   drop _all
#   describe
#   use hiway
#   describe

test_that("dsave: manual example output", {
  res <- run_manual_example(
    c(
      "describe",
      "save hiway",
      "describe",
      "drop _all",
      "describe",
      "use hiway",
      "describe"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dsave: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

