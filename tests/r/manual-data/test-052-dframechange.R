# Stata 19 Data Management Reference Manual — frame change
# https://www.stata.com/manuals/dframechange.pdf
#
# Example 1 assumes frames cars (auto.dta), default (census data), and work
# (nlswork.dta) are in memory:
#   frames dir
#   frame change cars
#   describe
#   frame change default

test_that("dframechange: manual example 1 switches among frames", {
  res <- run_manual_example(
    c(
      "use \"census.dta\", clear",
      "frame create cars",
      "frame cars: use \"auto.dta\"",
      "frame create work",
      "frame work: use \"nlswork.dta\"",
      "frames dir",
      "frame change cars",
      "describe",
      "frame change default"
    ),
    data = c("census", "nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "cars\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "default\\s+50\\s+x\\s+13;\\s+1980\\s+Census\\s+data\\s+by\\s+state")
  expect_manual_output_match(res, "work\\s+28534\\s+x\\s+21;\\s+National\\s+Longitudinal\\s+Survey")
  expect_manual_output_match(res, "Observations:\\s+74\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_manual_output_match(res, "make\\s+str18\\s+%-18s\\s+Make and model")
})

test_that("dframechange: R oracle validates the three frame datasets", {
  census <- manual_read_df("census")
  nls <- manual_read_df("nlswork")
  auto <- manual_read_df("auto")
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(auto), c(74L, 12L))
  expect_equal(dim(nls), c(28534L, 21L))
})
