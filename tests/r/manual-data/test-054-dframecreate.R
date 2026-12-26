# Stata 19 Data Management Reference Manual — frame create
# https://www.stata.com/manuals/dframecreate.pdf
#
# Example 1:
#   frame create cars
#   frame cars: use auto.dta

test_that("dframecreate: manual example 1 creates a frame and loads auto.dta", {
  res <- run_manual_example(
    c(
      "frame create cars",
      "frame cars: use auto.dta",
      "frame cars: describe",
      "frames dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+74\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_manual_output_match(res, "cars\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "default\\s+0\\s+x\\s+0")
})

test_that("dframecreate: R oracle validates the auto.dta frame contents", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(d$make[1], "AMC Concord")
})
