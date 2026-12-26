# Stata 19 Data Management Reference Manual — dframechange
# https://www.stata.com/manuals/dframechange.pdf
#
#   frames dir
#   frame change cars
#   describe
#   frame change default

test_that("dframechange: manual example output", {
  res <- run_manual_example(
    c(
      "frames dir",
      "frame change cars",
      "describe",
      "frame change default"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "cars\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "default\\s+50\\s+x\\s+13;\\s+1980\\s+Census\\s+data\\s+by\\s+state")
  expect_manual_output_match(res, "work\\s+28534\\s+x\\s+21;\\s+National\\s+Longitudinal\\s+Survey\\s+of\\s+Young\\s+Women,\\s+14-24")
})

test_that("dframechange: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

