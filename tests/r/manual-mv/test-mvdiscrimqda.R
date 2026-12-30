# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimqda
# https://www.stata.com/manuals/mvdiscrimqda.pdf
# Commands extracted faithfully from the manual examples (4 commands).

test_that("MV manual mvdiscrimqda: examples", {
  res <- run_manual_example(
    c(
      "use \"rootstock.dta\"",
      "discrim qda y1 y2 y3 y4, group(rootstock) lootable",
      "estat errorrate, nopriors",
      "estat errorrate, nopriors looclass"
    ),
    data = c("rootstock")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

