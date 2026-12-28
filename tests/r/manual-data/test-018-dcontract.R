# Stata 19 Data Management Reference Manual — contract
# https://www.stata.com/manuals/dcontract.pdf
#
# Example 1:
#   use "auto2.dta"
#   contract rep78 foreign
#   list
#   use "auto2.dta", clear
#   contract rep78 foreign, zero
#   list

test_that("dcontract: manual example 1 tabulates frequencies with and without zero cells", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "contract rep78 foreign",
      "list",
      "use \"auto2.dta\", clear",
      "contract rep78 foreign, zero",
      "list"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+Poor\\s+Domestic\\s+2")
  expect_manual_output_match(res, "3\\.\\s+Average\\s+Domestic\\s+27")
  expect_manual_output_match(res, "4\\.\\s+Average\\s+Foreign\\s+3")
  expect_manual_output_match(res, "8\\.\\s+Excellent\\s+Foreign\\s+9")
  expect_manual_output_match(res, "9\\.\\s+\\.\\s+Domestic\\s+4")
  expect_manual_output_match(res, "10\\.\\s+\\.\\s+Foreign\\s+1")
  expect_manual_output_match(res, "2\\.\\s+Poor\\s+Foreign\\s+0")
  expect_manual_output_match(res, "4\\.\\s+Fair\\s+Foreign\\s+0")
  expect_manual_output_match(res, "12\\.\\s+\\.\\s+Foreign\\s+1")
})

test_that("dcontract: R oracle reproduces the auto2 frequency table", {
  d <- manual_read_df("auto2")
  tab <- table(d$rep78, d$foreign, useNA = "ifany")
  expect_equal(as.integer(tab), c(2, 8, 27, 9, 2, 4, 0, 0, 3, 9, 9, 1))
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
})
