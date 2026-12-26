# Stata 19 Data Management Reference Manual — frame put
# https://www.stata.com/manuals/dframeput.pdf
#
# Example 1:
#   use https://www.stata-press.com/data/r19/census
#   describe
#   frame put state region pop* medage death if pop > 5000000, into(pop5)
#   frame pop5: describe

test_that("dframeput: manual example 1 copies the subset into frame pop5", {
  res <- run_manual_example(
    c(
      "use \"census.dta\"",
      "describe",
      "frame put state region pop* medage death if pop > 5000000, into(pop5)",
      "frame pop5: describe",
      "display \"DEFAULT_N=\" _N"
    ),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+50\\s+1980 Census data by state")
  expect_manual_output_match(res, "Frame:\\s+pop5|frame pop5|pop5:")
  expect_manual_output_match(res, "Observations:\\s+14")
  expect_manual_output_match(res, "Variables:\\s+10")
  expect_manual_output_match(res, "state\\s+str14")
  expect_manual_output_match(res, "region\\s+int\\s+%-8\\.0g\\s+cenreg\\s+Census region")
  expect_manual_output_match(res, "pop\\s+long\\s+%12\\.0gc\\s+Population")
  expect_manual_output_match(res, "poplt5\\s+long\\s+%12\\.0gc\\s+Pop, < 5 year")
  expect_manual_output_match(res, "pop5_17\\s+long\\s+%12\\.0gc\\s+Pop, 5 to 17 years")
  expect_manual_output_match(res, "pop18p\\s+long\\s+%12\\.0gc\\s+Pop, 18 and older")
  expect_manual_output_match(res, "pop65p\\s+long\\s+%12\\.0gc\\s+Pop, 65 and older")
  expect_manual_output_match(res, "popurban\\s+long\\s+%12\\.0gc\\s+Urban population")
  expect_manual_output_match(res, "medage\\s+float\\s+%9\\.2f\\s+Median age")
  expect_manual_output_match(res, "death\\s+long\\s+%12\\.0gc\\s+Number of deaths")
  expect_identical(manual_num(res, "DEFAULT_N"), 50)
})

test_that("dframeput: R oracle confirms the census subset size and variables", {
  d <- manual_read_df("census")
  expect_equal(nrow(d), 50L)
  expect_equal(sum(d$pop > 5000000), 14L)
  expect_true(all(c("state", "region", "pop", "poplt5", "pop5_17", "pop18p",
                    "pop65p", "popurban", "medage", "death") %in% names(d)))
})
