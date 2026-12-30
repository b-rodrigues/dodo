# Stata 19 Multivariate Statistics Reference Manual — mvmdslong
# https://www.stata.com/manuals/mvmdslong.pdf
# Commands extracted faithfully from the manual examples (14 commands).

test_that("MV manual mvmdslong: examples", {
  res <- run_manual_example(
    c(
      "use \"morse_long.dta\"",
      "list in 1/10",
      "generate sim = freqsame/100",
      "mdslong sim, id(digit1 digit2) s2d(standard)",
      "use \"morse_wide.dta\", clear",
      "describe",
      "list",
      "reshape long d, i(digit) j(other)",
      "generate sim = d/100",
      "capture mdslong sim, id(digit other) s2d(standard) noplot",
      "mdslong sim, id(digit other) s2d(standard) force noplot",
      "use \"morse_long.dta\", clear",
      "generate sim = freqsame/100",
      "mdslong sim, id(digit1 digit2) s2d(standard) meth(nonmetric)"
    ),
    data = c("morse_long", "morse_wide")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

