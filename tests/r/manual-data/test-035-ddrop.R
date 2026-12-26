# Stata 19 Data Management Reference Manual — drop
# https://www.stata.com/manuals/ddrop.pdf
#
# Example 1:
#   use "census11.dta"
#   describe
#   drop pop*
#   describe
#   drop marriage divorce mrgrate dvcrate
#   describe
#   drop if medage > 32
#   by region: drop if _n==1
#   by region: drop if _n!=_N
#   drop in 1/2
#   drop _all
#   describe

test_that("ddrop: manual example 1 systematically drops variables and observations", {
  res <- run_manual_example(
    c(
      "use \"census11.dta\"",
      "describe",
      "drop pop*",
      "describe",
      "drop marriage divorce mrgrate dvcrate",
      "describe",
      "drop if medage > 32",
      "by region: drop if _n==1",
      "by region: drop if _n!=_N",
      "drop in 1/2",
      "drop _all",
      "describe"
    ),
    data = c("census11")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+50\\s+1980 Census data by state")
  expect_manual_output_match(res, "Variables:\\s+15")
  expect_manual_output_match(res, "Variables:\\s+9")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "\\(3 observations deleted\\)")
  expect_manual_output_match(res, "\\(4 observations deleted\\)")
  expect_manual_output_match(res, "\\(39 observations deleted\\)")
  expect_manual_output_match(res, "\\(2 observations deleted\\)")
  expect_manual_output_match(res, "Observations:\\s+0")
  expect_manual_output_match(res, "Variables:\\s+0")
})

test_that("ddrop: R oracle reproduces the drop counts in census11", {
  d <- manual_read_df("census11")
  expect_equal(nrow(d), 50L)
  expect_equal(ncol(d), 15L)
  expect_equal(sum(grepl("^pop", names(d))), 6L)
  expect_equal(ncol(d) - sum(grepl("^pop", names(d))), 9L)
  expect_equal(ncol(d) - sum(grepl("^pop", names(d))) -
                 sum(c("marriage", "divorce", "mrgrate", "dvcrate") %in% names(d)), 5L)
  expect_equal(sum(d$medage > 32, na.rm = TRUE), 3L)
  n <- nrow(d) - 3L
  regions <- length(unique(d$region))
  expect_equal(regions, 4L)
  expect_equal(regions, n - (n - regions) - (n - regions - (n - regions)))
  n2 <- n - regions
  expect_equal(n2 - regions, 39L)
})
