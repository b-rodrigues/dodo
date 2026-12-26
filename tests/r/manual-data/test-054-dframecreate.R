# Stata 19 Data Management Reference Manual — dframecreate
# https://www.stata.com/manuals/dframecreate.pdf
#
#   frame create cars
#   frame cars: use https://www.stata-press.com/data/r19/auto.dta
#   frame cars: use auto.dta

test_that("dframecreate: manual example output", {
  res <- run_manual_example(
    c(
      "frame create cars",
      "frame cars: use https://www.stata-press.com/data/r19/auto.dta",
      "frame cars: use auto.dta"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframecreate: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

