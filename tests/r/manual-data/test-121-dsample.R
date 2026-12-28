# Stata 19 Data Management Reference Manual — sample
# https://www.stata.com/manuals/dsample.pdf
#
# Example 1:
#   use "nlswork.dta"
#   describe, short
#   sample 10
#   describe, short
#
# Example 2:
#   use "nlswork.dta", clear
#   tab race
#   sample 10 if race == 1
#   describe, short
#   display .10*20180 + 8051 + 303
#
# Example 3:
#   use "nlswork.dta", clear
#   sample 10, by(race)
#   tab race

test_that("dsample: manual example 1 draws a 10 percent sample of nlswork", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "describe, short",
      "sample 10",
      "describe, short"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+28,534")
  expect_manual_output_match(res, "Variables:\\s+21")
  expect_manual_output_match(res, "\\(25,681 observations deleted\\)")
  expect_manual_output_match(res, "Observations:\\s+2,853")
})

test_that("dsample: manual example 2 samples whites conditional on race", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\", clear",
      "tab race",
      "sample 10 if race == 1",
      "describe, short",
      "display .10*20180 + 8051 + 303"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "White\\s+20,180\\s+70\\.72\\s+70\\.72")
  expect_manual_output_match(res, "Black\\s+8,051\\s+28\\.22\\s+98\\.94")
  expect_manual_output_match(res, "Other\\s+303\\s+1\\.06\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+28,534\\s+100\\.00")
  expect_manual_output_match(res, "\\(18,162 observations deleted\\)")
  expect_manual_output_match(res, "Observations:\\s+10,372")
  expect_manual_output_match(res, "^\\s*10372\\s*$")
})

test_that("dsample: manual example 3 samples within each race group", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\", clear",
      "sample 10, by(race)",
      "tab race"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(25,681 observations deleted\\)")
  expect_manual_output_match(res, "White\\s+2,018\\s+70\\.73\\s+70\\.73")
  expect_manual_output_match(res, "Black\\s+805\\s+28\\.22\\s+28\\.22|Black\\s+805\\s+28\\.22\\s+98\\.95")
  expect_manual_output_match(res, "Other\\s+30\\s+1\\.05\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+2,853\\s+100\\.00")
})

test_that("dsample: R oracle confirms the nlswork race frequencies", {
  d <- manual_read_df("nlswork")
  expect_equal(nrow(d), 28534L)
  expect_equal(sum(d$race == 1), 20180L)
  expect_equal(sum(d$race == 2), 8051L)
  expect_equal(sum(d$race == 3), 303L)
  expect_equal(round(0.10 * 20180) + 8051 + 303, 10372)
})
