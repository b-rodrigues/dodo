# Stata 19 Multivariate Statistics Reference Manual — mvmdspostestimationplots
# https://www.stata.com/manuals/mvmdspostestimationplots.pdf
# Commands extracted faithfully from the manual examples (6 commands).

test_that("MV manual mvmdspostestimationplots: examples", {
  res <- run_manual_example(
    c(
      "use \"morse_long.dta\"",
      "generate sim = freqsame/100",
      "mdslong sim, id(digit1 digit2) s2d(standard) noplot",
      "mdsconfig, title(Morse code digit dissimilarity) subtitle(Data: Rothkopf 1957)",
      "mdsshepard",
      "mdsshepard, separate"
    ),
    data = c("morse_long")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

