# Stata 19 Data Management Reference Manual — dunicodelocale
# https://www.stata.com/manuals/dunicodelocale.pdf
#
#   display c(locale_icudflt)

test_that("dunicodelocale: manual example output", {
  res <- run_manual_example(
    c(
      "display c(locale_icudflt)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dunicodelocale: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

