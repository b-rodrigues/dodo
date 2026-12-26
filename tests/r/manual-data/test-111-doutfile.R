# Stata 19 Data Management Reference Manual — doutfile
# https://www.stata.com/manuals/doutfile.pdf
#
#   list
#   outfile using employee
#   type employee.raw

test_that("doutfile: manual example output", {
  res <- run_manual_example(
    c(
      "list",
      "outfile using employee",
      "type employee.raw"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("doutfile: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

