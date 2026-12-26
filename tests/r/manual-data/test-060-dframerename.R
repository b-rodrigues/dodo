# Stata 19 Data Management Reference Manual — frame rename
# https://www.stata.com/manuals/dframerename.pdf
#
# Example 1 assumes several frames in memory:
#   frames dir
#   frame rename default census
#   frame rename cars automobiles
#   frames dir

rename_setup <- c(
  "use \"census.dta\"",
  "frame create cars",
  "frame cars: use \"auto.dta\"",
  "frame create work",
  "frame work: use \"nlswork.dta\""
)

test_that("dframerename: manual example 1 shows the frames before renaming", {
  res <- run_manual_example(c(rename_setup, "frames dir"),
                            data = c("census", "nlswork"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "cars\\s+74 x 12;\\s+1978 automobile data")
  expect_manual_output_match(res, "default\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res, "work\\s+28,?534 x 21;\\s+National Longitudinal Survey of Young Women, 14-24")
  expect_manual_output_match(res, "years old in 1968")
})

test_that("dframerename: manual example 1 renames default and cars", {
  res <- run_manual_example(c(
    rename_setup,
    "frame rename default census",
    "frame rename cars automobiles",
    "frames dir"
  ), data = c("census", "nlswork"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "automobiles\\s+74 x 12;\\s+1978 automobile data")
  expect_manual_output_match(res, "census\\s+50 x 13;\\s+1980 Census data by state")
  expect_manual_output_match(res, "work\\s+28,?534 x 21;\\s+National Longitudinal Survey of Young Women, 14-24")
  expect_manual_output_no_match(res, "^\\s*(\\*\\s*)?cars\\s+74 x 12")
  expect_manual_output_no_match(res, "^\\s*(\\*\\s*)?default\\s+50 x 13")
})

test_that("dframerename: R oracle confirms the frame datasets match the manual listing", {
  census <- manual_read_df("census")
  auto <- manual_read_df("auto")
  nlswork <- manual_read_df("nlswork")
  expect_equal(dim(census), c(50L, 13L))
  expect_equal(dim(auto), c(74L, 12L))
  expect_equal(dim(nlswork), c(28534L, 21L))
})
