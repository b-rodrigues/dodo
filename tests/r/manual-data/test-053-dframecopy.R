# Stata 19 Data Management Reference Manual — frame copy
# https://www.stata.com/manuals/dframecopy.pdf
#
# Example 1:
#   frame copy default counties
#   frame copy uscounties counties, replace
#   tempname newframe
#   frame copy counties `newframe'

test_that("dframecopy: manual example 1 copies frames and replaces a frame", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "frame copy default counties",
      "frames dir",
      "frame create uscounties",
      "frame uscounties: use \"census.dta\"",
      "frame copy uscounties counties, replace",
      "frames dir",
      "tempname newframe",
      "frame copy counties `newframe'",
      "frames dir"
    ),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "default\\s+74\\s+x\\s+12")
  expect_manual_output_match(res, "counties\\s+74\\s+x\\s+12")
  expect_manual_output_match(res, "uscounties\\s+50\\s+x\\s+13")
  expect_manual_output_match(res, "counties\\s+50\\s+x\\s+13")
})

test_that("dframecopy: R oracle validates the copied frame datasets", {
  auto <- manual_read_df("auto")
  census <- manual_read_df("census")
  expect_equal(dim(auto), c(74L, 12L))
  expect_equal(dim(census), c(50L, 13L))
})
