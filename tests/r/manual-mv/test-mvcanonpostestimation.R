# Stata 19 Multivariate Statistics Reference Manual — mvcanonpostestimation
# https://www.stata.com/manuals/mvcanonpostestimation.pdf
# Commands extracted faithfully from the manual examples (18 commands).

test_that("MV manual mvcanonpostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "quietly canon (length weight headroom trunk) (displ mpg gear_ratio turn)",
      "predict physical, u corr(1)",
      "predict mechanical, v corr(1)",
      "correlate mechanical physical",
      "drop mechanical physical",
      "estat loadings",
      "matrix load2 = r(canload22)",
      "predict mechanical1, v corr(1)",
      "predict mechanical2, v corr(2)",
      "predict mechanical3, v corr(3)",
      "predict mechanical4, v corr(4)",
      "quietly canon (mechanical1-mechanical4) (displ mpg gear_ratio turn)",
      "estat correlation",
      "matlist load2, format(%8.4f) border(bottom)",
      "quietly canon (length weight headroom trunk) (displ mpg gear_ratio turn)",
      "estat rotate, loadings",
      "estat rotatecompare"
    ),
    data = c("auto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

