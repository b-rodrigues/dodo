# Stata 19 Multivariate Statistics Reference Manual — mvcapostestimation
# https://www.stata.com/manuals/mvcapostestimation.pdf
# Commands extracted faithfully from the manual examples (14 commands).

test_that("MV manual mvcapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"ca_smoking.dta\"",
      "ca rank smoking, dim(1)",
      "estat profiles",
      "estat distances, nocolumn",
      "estat distances, nocolumn approx",
      "estat table, fit obs",
      "quietly ca rank smoking, normalize(symmetric) dim(2)",
      "predict r1, row(1)",
      "predict c1, col(1)",
      "describe r1 c1",
      "correlate r1 c1",
      "predict r2, row(2)",
      "predict c2, col(2)",
      "correlate r1 r2 c1 c2"
    ),
    data = c("ca_smoking")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

