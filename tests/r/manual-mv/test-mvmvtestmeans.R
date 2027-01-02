# Stata 19 Multivariate Statistics Reference Manual — mvmvtestmeans
# https://www.stata.com/manuals/mvmvtestmeans.pdf
# Commands extracted faithfully from the manual examples (21 commands).

test_that("MV manual mvmvtestmeans: examples", {
  res <- run_manual_example(
    c(
      "use \"milktruck.dta\"",
      "summarize",
      "mvtest means fuel repair capital, equal",
      "use \"turnip.dta\"",
      "summarize y*",
      "matrix Mstd = (15.0, 6.0, 2.85)",
      "mvtest means y* , equals(Mstd)",
      "use \"milktruck.dta\"",
      "matrix C = 1, -1, 0 \\ 0, 1, -1",
      "matrix list C",
      "mvtest means fuel repair capital, linear(C)",
      "matrix Czero = C, (0 \\ 0)",
      "matrix list Czero",
      "mvtest means fuel repair capital, linear(Czero)",
      "use \"metabolic.dta\"",
      "mvtest means y1 y2, by(group)",
      "mvtest means y1 y2 if group < 3, by(group)",
      "mvtest means y1 y2 if group < 3, by(group) heterogeneous",
      "capture mvtest means y1 y2, by(group) heterogeneous",
      "mvtest means y1 y2 if group < 4, by(group) heterogeneous",
      "mvtest means y1 y2 if group < 4, by(group) lr"
    ),
    data = c("milktruck", "turnip", "metabolic")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Hotelling T2\\s*=", c(35.25), tol = 0.05)
  expect_manual_row_approx(res, "Wilks' lambda", c(0.1596), tol = 0.002)
})

