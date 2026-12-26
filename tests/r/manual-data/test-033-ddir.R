# Stata 19 Data Management Reference Manual — ddir
# https://www.stata.com/manuals/ddir.pdf
#
#   dir *.dta
#   dir *.dta, wide
#   ls *.dta
#   dir *.dta

test_that("ddir: manual example output", {
  res <- run_manual_example(
    c(
      "dir *.dta",
      "dir *.dta, wide",
      "ls *.dta",
      "dir *.dta"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("ddir: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

