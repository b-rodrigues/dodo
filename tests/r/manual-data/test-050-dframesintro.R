# Stata 19 Data Management Reference Manual — frames intro
# https://www.stata.com/manuals/dframesintro.pdf
#
# Executable frame workflow from the "Current frame", "Creating new frames",
# and "Switching frames" sections:
#   sysuse auto
#   frame
#   frame rename default genesis
#   frame
#   frames dir
#   frame create second
#   frame dir
#   frames change second
#   count
#   cwf genesis
#   count

test_that("dframesintro: manual frame workflow renames, creates, and switches frames", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "frame",
      "frame rename default genesis",
      "frame",
      "frames dir",
      "frame create second",
      "frame dir",
      "frames change second",
      "count",
      "cwf genesis",
      "count"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "current frame is default")
  expect_manual_output_match(res, "current frame is genesis")
  expect_manual_output_match(res, "genesis\\s+74\\s+x\\s+12")
  expect_manual_output_match(res, "second\\s+0\\s+x\\s+0")
  expect_manual_output_match(res, "\\b0\\b")
  expect_manual_output_match(res, "\\b74\\b")
})

test_that("dframesintro: R oracle validates the auto frame dimensions", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
})
