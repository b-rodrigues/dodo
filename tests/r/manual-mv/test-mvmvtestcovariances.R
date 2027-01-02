# Stata 19 Multivariate Statistics Reference Manual — mvmvtestcovariances
# https://www.stata.com/manuals/mvmvtestcovariances.pdf
# Commands extracted faithfully from the manual examples (11 commands).

test_that("MV manual mvmvtestcovariances: examples", {
  res <- run_manual_example(
    c(
      "use \"milktruck.dta\"",
      "mvtest covariances fuel repair capital, diagonal",
      "mvtest covariances fuel repair capital, spherical",
      "mvtest covariances fuel repair capital, compound",
      "mvtest covariances fuel repair capital, block(fuel repair || capital)",
      "canon (fuel repair) (capital)",
      "mat B = (30, 15, 0 \\ 15, 20, 0 \\ 0, 0, 10)",
      "matrix list B",
      "mvtest covariances fuel repair capital, equals(B)",
      "use \"genderpsych.dta\"",
      "mvtest covariances y1 y2 y3 y4, by(gender)"
    ),
    data = c("milktruck", "genderpsych")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Modified LR chi2", c(14.5606), tol = 0.01, label = "Box M modified LR")
  expect_manual_row_approx(res, "Box F\\(10,", c(18377.7, 1.35, 0.1950), tol = 0.5, label = "Box F")
})

