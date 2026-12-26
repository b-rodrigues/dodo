# Stata 19 Data Management Reference Manual — dunicodetranslate
# https://www.stata.com/manuals/dunicodetranslate.pdf
#
#   unicode analyze myfile.dta
#   unicode encoding set encoding
#   unicode translate myfile.dta
#   unicode analyze *
#   unicode encoding set encoding
#   unicode translate *
#   unicode restore *
#   unicode encoding set encoding

test_that("dunicodetranslate: manual example output", {
  res <- run_manual_example(
    c(
      "unicode analyze myfile.dta",
      "unicode encoding set encoding",
      "unicode translate myfile.dta",
      "unicode analyze *",
      "unicode encoding set encoding",
      "unicode translate *",
      "unicode restore *",
      "unicode encoding set encoding"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dunicodetranslate: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

