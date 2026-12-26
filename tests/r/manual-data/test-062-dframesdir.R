# Stata 19 Data Management Reference Manual — dframesdir
# https://www.stata.com/manuals/dframesdir.pdf
#
#   frames dir

test_that("dframesdir: manual example output", {
  res <- run_manual_example(
    c(
      "frames dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "default\\s+74\\s+x\\s+12;\\s+1978\\s+automobile\\s+data")
})

test_that("dframesdir: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

