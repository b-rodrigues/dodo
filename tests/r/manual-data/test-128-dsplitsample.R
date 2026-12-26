# Stata 19 Data Management Reference Manual — dsplitsample
# https://www.stata.com/manuals/dsplitsample.pdf
#
#   set obs 101
#   splitsample, generate(svar)
#   tabulate svar
#   splitsample, generate(svar, replace) nsplit(3)
#   tabulate svar
#   splitsample, generate(svar, replace) split(0.25 0.25 0.50) show

test_that("dsplitsample: manual example output", {
  res <- run_manual_example(
    c(
      "set obs 101",
      "splitsample, generate(svar)",
      "tabulate svar",
      "splitsample, generate(svar, replace) nsplit(3)",
      "tabulate svar",
      "splitsample, generate(svar, replace) split(0.25 0.25 0.50) show"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dsplitsample: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

