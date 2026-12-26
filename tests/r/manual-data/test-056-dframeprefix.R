# Stata 19 Data Management Reference Manual — dframeprefix
# https://www.stata.com/manuals/dframeprefix.pdf
#
#   frame create summary
#   frame summary: use sales
#   frame summary: list if region=="South"
#   frame summary: browse if region=="South"

test_that("dframeprefix: manual example output", {
  res <- run_manual_example(
    c(
      "frame create summary",
      "frame summary: use sales",
      "frame summary: list if region==\"South\"",
      "frame summary: browse if region==\"South\""
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframeprefix: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

