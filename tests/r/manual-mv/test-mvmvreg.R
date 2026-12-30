# Stata 19 Multivariate Statistics Reference Manual — mvmvreg
# https://www.stata.com/manuals/mvmvreg.pdf
# Commands extracted faithfully from the manual examples (9 commands).

test_that("MV manual mvmvreg: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "mvreg headroom trunk turn = price mpg displ gear_ratio length weight",
      "mvreg, notable noheader corr",
      "test mpg displacement gear_ratio",
      "test [headroom]",
      "test [trunk], accum",
      "test [turn], accum",
      "test length",
      "test [headroom]length [turn]length"
    ),
    data = c("auto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

