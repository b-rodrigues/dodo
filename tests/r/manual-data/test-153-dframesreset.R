# Stata 19 Data Management Reference Manual — frames reset
# https://www.stata.com/manuals/dframesreset.pdf
#
# Example 1:
#   frames dir
#      cars       74 x 12; 1978 automobile data
#      default 50 x 13; 1980 Census data by state
#      work       28534 x 21; National Longitudinal Survey of Young Women, 14-24
#                    years of age in 1968
#     (output omitted)
#   frames reset
#   frames dir
#     default 0 x 0
#
# clear frames is a synonym for frames reset.

test_that("dframesreset: manual example frames dir reports the populated frames", {
  res <- run_manual_example(
    c(
      "use \"census.dta\"",
      "frame create cars",
      "frame cars: use \"auto.dta\"",
      "frame create work",
      "frame work: use \"nlswork.dta\"",
      "frames dir"
    ),
    data = c("census", "nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "default\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res, "cars\\s+74 x 12;\\s+1978 automobile data")
  expect_manual_output_match(res, "work\\s+28534 x 21;")
})

test_that("dframesreset: manual example frames reset leaves only an empty default frame", {
  res <- run_manual_example(
    c(
      "use \"census.dta\"",
      "frame create cars",
      "frame cars: use \"auto.dta\"",
      "frame create work",
      "frame work: use \"nlswork.dta\"",
      "frames reset",
      "frames dir",
      "display \"N=\" _N"
    ),
    data = c("census", "nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "default\\s+0 x 0\\b")
  expect_manual_output_no_match(res, "\\bcars\\s+74 x 12")
  expect_manual_output_no_match(res, "\\bwork\\s+28534 x 21")
  expect_identical(manual_num(res, "N"), 0)
})

test_that("dframesreset: clear frames synonym also removes all frames", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "frame create cars",
    "frame cars: use \"auto.dta\"",
    "frame create work",
    "frame work: use \"auto.dta\"",
    "clear frames",
    "frames dir",
    "display \"N=\" _N"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "default\\s+0 x 0\\b")
  expect_manual_output_no_match(res, "\\bcars\\s+74 x 12")
  expect_manual_output_no_match(res, "\\bwork\\s+74 x 12")
  expect_identical(manual_num(res, "N"), 0)
})

test_that("dframesreset: R oracle validates the fixture dimensions shown in frames dir", {
  census <- manual_read_df("census")
  auto <- manual_read_df("auto")
  nlswork <- manual_read_df("nlswork")
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(auto), c(74L, 12L))
  expect_equal(dim(nlswork), c(28534L, 21L))
})
