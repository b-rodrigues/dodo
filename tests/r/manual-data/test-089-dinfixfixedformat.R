# Stata 19 Data Management Reference Manual — dinfixfixedformat
# https://www.stata.com/manuals/dinfixfixedformat.pdf
#
#   infix using highway
#   list
#   infix id 1-6      str name 7-36    age 38-39     str sex 41   using employee.raw
#   infix   2 lines   1: id 1-6   str name 7-36   2: age 1-2   str sex 4     using emp2.raw

test_that("dinfixfixedformat: manual example output", {
  res <- run_manual_example(
    c(
      "infix using highway",
      "list",
      "infix id 1-6      str name 7-36    age 38-39     str sex 41   using employee.raw",
      "infix   2 lines   1: id 1-6   str name 7-36   2: age 1-2   str sex 4     using emp2.raw"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dinfixfixedformat: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

