# Stata 19 Multivariate Statistics Reference Manual — mvscoreplot
# https://www.stata.com/manuals/mvscoreplot.pdf
# Commands extracted faithfully from the manual examples (7 commands).

test_that("MV manual mvscoreplot: examples", {
  res <- run_manual_example(
    c(
      "use \"renpainters.dta\"",
      "pca composition drawing colour expression",
      "loadingplot",
      "scoreplot",
      "scoreplot, mlabel(painter) aspect(1) xlabel(-2(1)3) ylabel(-2(1)3) title(Renaissance painters)",
      "rotate",
      "scoreplot, mlabel(painter) components(3) combined aspect(.8) xlabel(-2(1)3) ylabel(-2(1)2)"
    ),
    data = c("renpainters")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

