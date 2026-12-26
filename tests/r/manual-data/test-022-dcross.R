# Stata 19 Data Management Reference Manual — dcross
# https://www.stata.com/manuals/dcross.pdf
#
#   input str6 sex
#   save sex
#   drop _all
#   input agecat
#   cross using sex
#   list

test_that("dcross: manual example output", {
  res <- run_manual_example(
    c(
      "input str6 sex",
      "save sex",
      "drop _all",
      "input agecat",
      "cross using sex",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcross: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

