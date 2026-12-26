# Stata 19 Data Management Reference Manual — rename
# https://www.stata.com/manuals/drename.pdf
#
# Example 1:
#   use "renamexmpl.dta"
#   describe
#   rename exp experience
#   rename inc income
#   describe

test_that("drename: manual example 1 renames exp and inc", {
  res <- run_manual_example(
    c(
      "use \"renamexmpl.dta\"",
      "describe",
      "rename exp experience",
      "rename inc income",
      "describe"
    ),
    data = c("renamexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+277")
  expect_manual_output_match(res, "Variables:\\s+6")
  expect_manual_output_match(res, "famid\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "edu\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "exp\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "promo\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "sex\\s+float\\s+%9\\.0g\\s+sex")
  expect_manual_output_match(res, "inc\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "experience\\s+float\\s+%9\\.0g")
  expect_manual_output_match(res, "income\\s+float\\s+%9\\.0g")
})

test_that("drename: R oracle confirms renamexmpl variables", {
  d <- manual_read_df("renamexmpl")
  expect_equal(nrow(d), 277L)
  expect_equal(names(d), c("famid", "edu", "exp", "promo", "sex", "inc"))
  expect_true(is.numeric(d$exp))
  expect_true(is.numeric(d$inc))
})
