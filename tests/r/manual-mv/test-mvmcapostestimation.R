# Stata 19 Multivariate Statistics Reference Manual — mvmcapostestimation
# https://www.stata.com/manuals/mvmcapostestimation.pdf
# Commands extracted faithfully from the manual examples (17 commands).

test_that("MV manual mvmcapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"issp93.dta\"",
      "mca A-D, method(joint)",
      "estat coordinates, norm(principal)",
      "estat subinertia",
      "mca A-D, method(indicator) points(A)",
      "predict double a1, score(A)",
      "predict double b1, score(B)",
      "predict double c1, score(C)",
      "predict double d1, score(D)",
      "predict double r1, rowscore",
      "mat Ev = e(Ev)",
      "scalar phi1 = Ev[1,1]",
      "generate double rc = (a1+b1+c1+d1)/(4*sqrt(phi1))",
      "assert reldif(rc, r1) < 1e-14",
      "alpha a1 b1 c1 d1",
      "scalar alpha = (4/(4-1))*(1-1/(4*phi1))",
      "display alpha"
    ),
    data = c("issp93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

