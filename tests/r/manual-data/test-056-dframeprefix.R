# Stata 19 Data Management Reference Manual — frame prefix
# https://www.stata.com/manuals/dframeprefix.pdf
#
# Example of interactive use:
#   frame create summary
#   frame summary: use sales
#   frame summary: list if region=="South"
#   frame summary: browse if region=="South"

test_that("dframeprefix: manual interactive example leaves the current frame unchanged", {
  sales <- data.frame(
    region = c("North", "South", "East", "West"),
    sales = c(412000, 532399, 298000, 354000),
    cost = c(255000, 330499, 180000, 210000)
  )
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "frame create summary",
      "frame summary: use sales",
      "frame summary: list if region==\"South\"",
      "frame summary: browse if region==\"South\"",
      "display \"CURRENT_N=\" _N",
      "frame summary: display \"SUMMARY_N=\" _N"
    ),
    dfs = list(sales = sales)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "South\\s+532399\\s+330499")
  expect_identical(manual_num(res, "CURRENT_N"), 74)
  expect_identical(manual_num(res, "SUMMARY_N"), 4)
})

test_that("dframeprefix: R oracle confirms the South totals shown in the example", {
  sales <- data.frame(
    region = c("North", "South", "East", "West"),
    sales = c(412000, 532399, 298000, 354000),
    cost = c(255000, 330499, 180000, 210000)
  )
  south <- sales[sales$region == "South", ]
  expect_equal(nrow(south), 1L)
  expect_equal(south$sales, 532399)
  expect_equal(south$cost, 330499)
})
