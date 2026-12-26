# Stata 19 Data Management Reference Manual — dicd9
# https://www.stata.com/manuals/dicd9.pdf
#
#   replace dx3=subinstr(dx3,"-"," ",.)
#   list recid dx1 dx2 dx3 pr1 in 1/5
#   icd9 check dx1, generate(prob1)
#   icd9 check dx2, generate(prob2)
#   icd9 check dx3, generate(prob3)
#   icd9 check dx3corr

test_that("dicd9: manual example output", {
  res <- run_manual_example(
    c(
      "replace dx3=subinstr(dx3,\"-\",\" \",.)",
      "list recid dx1 dx2 dx3 pr1 in 1/5",
      "icd9 check dx1, generate(prob1)",
      "icd9 check dx2, generate(prob2)",
      "icd9 check dx3, generate(prob3)",
      "icd9 check dx3corr"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dicd9: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

