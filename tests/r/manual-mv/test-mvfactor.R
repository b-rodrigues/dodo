# Stata 19 Multivariate Statistics Reference Manual — mvfactor
# https://www.stata.com/manuals/mvfactor.pdf
# Commands extracted faithfully from the manual examples (14 commands).

test_that("MV manual mvfactor: examples", {
  res <- run_manual_example(
    c(
      "use \"bg2.dta\"",
      "describe",
      "factor bg2cost1-bg2cost6",
      "factor, altdivisor",
      "factor bg2cost1-bg2cost6, pcf",
      "factor bg2cost1-bg2cost6, ipf",
      "factor bg2cost1-bg2cost6, ipf factors(2) blanks(.30)",
      "factor bg2cost1-bg2cost6, ml factors(2)",
      "matrix C = (1.000, 0.943,     0.771 \\ 0.943, 1.000,     0.605 \\ 0.771, 0.605,     1.000)",
      "factormat C, n(979) names(visual hearing taste) fac(1) ipf",
      "matrix Cup = (1.000, 0.943, 0.771, 1.000, 0.605, 1.000)",
      "factormat Cup, n(979) shape(upper) fac(2) names(visual hearing taste)",
      "matrix Clow = (1.000, 0.943, 1.000, 0.771, 0.605, 1.000)"
    ),
    data = c("bg2")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Factor1\\b", c(0.85389, 0.31282, 1.0310, 1.0310), tol = 1e-3, occurrence = 1)
  expect_manual_row_approx(res, "^\\s*Factor2\\b", c(0.54107, 0.51786, 0.6533, 1.6844), tol = 1e-3, occurrence = 1)
  expect_manual_row_approx(res, "^\\s*bg2cost1\\b", c(0.2470, 0.3670, -0.0446, 0.8023), tol = 1e-3, occurrence = 2)
})

