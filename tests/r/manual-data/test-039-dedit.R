# Stata 19 Data Management Reference Manual — edit
# https://www.stata.com/manuals/dedit.pdf
#
# Remarks and examples (logging changes):
#   edit
#   replace mpg = 22.5 in 5

test_that("dedit: manual edit example logs the replacement command", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "edit",
      "replace mpg = 22.5 in 5",
      "list mpg in 5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 real change made\\)")
  expect_manual_output_match(res, "5\\.\\s+22\\.5")
})

test_that("dedit: R oracle checks the original row 5 mpg value", {
  d <- manual_read_df("auto")
  expect_equal(d$mpg[5], 15)
  expect_true(22.5 != d$mpg[5])
})
