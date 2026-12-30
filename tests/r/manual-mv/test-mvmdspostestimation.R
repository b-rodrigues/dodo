# Stata 19 Multivariate Statistics Reference Manual — mvmdspostestimation
# https://www.stata.com/manuals/mvmdspostestimation.pdf
# Commands extracted faithfully from the manual examples (11 commands).

test_that("MV manual mvmdspostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"morse_long.dta\"",
      "generate sim = freqsame/100",
      "mdslong sim, id(digit1 digit2) s2d(standard) noplot",
      "estat config",
      "estat stress",
      "estat quantiles",
      "estat correlations",
      "predict tdissim eudist resid, pairwise",
      "list in 1/10",
      "predict d1 d2, config saving(digitdata)",
      "describe digit* d1 d2 using digitdata"
    ),
    data = c("morse_long")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

