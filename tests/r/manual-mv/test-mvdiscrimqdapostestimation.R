# Stata 19 Multivariate Statistics Reference Manual — mvdiscrimqdapostestimation
# https://www.stata.com/manuals/mvdiscrimqdapostestimation.pdf
# Commands extracted faithfully from the manual examples (13 commands).

test_that("MV manual mvdiscrimqdapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"skulls.dta\"",
      "discrim qda x1 x2 x3 x4, group(predynastic)",
      "estat covariance",
      "estat correlations, p",
      "input\n. 127 129 95 51\nend",
      "predict grp",
      "predict pr1 pr2, pr",
      "label values grp epoch",
      "list x* grp pr1 pr2 in 21",
      "estat list in 21, varlist",
      "use \"rootstock.dta\", clear",
      "discrim qda y1 y2 y3 y4, group(rootstock) notable",
      "estat grdistances, all"
    ),
    data = c("skulls", "rootstock")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

