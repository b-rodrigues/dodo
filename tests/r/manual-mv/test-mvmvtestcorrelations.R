# Stata 19 Multivariate Statistics Reference Manual — mvmvtestcorrelations
# https://www.stata.com/manuals/mvmvtestcorrelations.pdf
# Commands extracted faithfully from the manual examples (7 commands).

test_that("MV manual mvmvtestcorrelations: examples", {
  res <- run_manual_example(
    c(
      "use \"milktruck.dta\"",
      "mvtest correlations fuel repair capital, compound",
      "matrix C = (1, 0.75, 0 \\ 0.75, 1, 0 \\ 0, 0, 1)",
      "matrix list C",
      "mvtest correlations fuel repair capital, equals(C)",
      "use \"genderpsych.dta\"",
      "mvtest correlations y1 y2 y3 y4, by(gender)"
    ),
    data = c("milktruck", "genderpsych")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Lawley chi2\\(2\\)", c(7.75), tol = 0.05)
  expect_manual_row_approx(res, "Jennrich chi2\\(3\\)", c(4.55), tol = 0.05)
  expect_manual_row_approx(res, "Jennrich chi2\\(6\\)", c(5.01), tol = 0.05)
})

