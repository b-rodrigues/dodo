# Stata 19 Data Management Reference Manual — frames dir
# https://www.stata.com/manuals/dframesdir.pdf
#
# Example 1 assumes several frames in memory:
#   frames dir
# Manual output:
#   * afewcars 74 x 3; Subset of auto.dta
#     default  74 x 12; 1978 automobile data
#   * work     3142 x 10; National Longitudinal Survey of Young Women, 14-24
#                    years old in 1968
#   Note: Frames marked with * contain unsaved data.

test_that("dframesdir: manual example 1 lists frames with dimensions and labels", {
  work <- as.data.frame(matrix(0, nrow = 3142L, ncol = 10L))
  names(work) <- paste0("v", seq_len(10L))
  attr(work, "label") <- "National Longitudinal Survey of Young Women, 14-24 years old in 1968"

  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "frame put make price mpg, into(afewcars)",
      "frame create work",
      "frame work: use \"work.dta\"",
      "frames dir"
    ),
    dfs = list(work = work)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?afewcars\\s+74 x 3;")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?default\\s+74 x 12;\\s+1978 automobile data")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?work\\s+3,?142 x 10;\\s+National Longitudinal Survey of Young Women, 14-24")
  expect_manual_output_match(res, "years old in 1968")
  expect_manual_output_match(res, "Note: Frames marked with \\* contain unsaved data\\.")
})

test_that("dframesdir: R oracle confirms the auto dimensions and label", {
  auto <- manual_read_df("auto")
  expect_equal(dim(auto), c(74L, 12L))
  raw <- haven::read_dta(manual_data_path("auto"))
  expect_equal(attr(raw, "label"), "1978 automobile data")
})
