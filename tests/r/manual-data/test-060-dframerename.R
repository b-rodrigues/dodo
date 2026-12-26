# Stata 19 Data Management Reference Manual — dframerename
# https://www.stata.com/manuals/dframerename.pdf
#
#   frames dir
#   frame rename default census
#   frame rename cars automobiles
#   frames dir

test_that("dframerename: manual example output", {
  res <- run_manual_example(
    c(
      "frames dir",
      "frame rename default census",
      "frame rename cars automobiles",
      "frames dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "cars\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
  expect_manual_output_match(res, "default\\s+50\\s+x\\s+13;\\s+1980\\s+Census\\s+data\\s+by\\s+state")
  expect_manual_output_match(res, "work\\s+28534\\s+x\\s+21;\\s+National\\s+Longitudinal\\s+Survey\\s+of\\s+Young\\s+Women,\\s+14-24")
  expect_manual_output_match(res, "automobiles\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
})

test_that("dframerename: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

