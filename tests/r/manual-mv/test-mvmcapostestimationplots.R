# Stata 19 Multivariate Statistics Reference Manual — mvmcapostestimationplots
# https://www.stata.com/manuals/mvmcapostestimationplots.pdf
# Commands extracted faithfully from the manual examples (3 commands).

test_that("MV manual mvmcapostestimationplots: examples", {
  res <- run_manual_example(
    c(
      "use \"issp93.dta\"",
      "mca A-D, method(joint)",
      "mcaprojection, norm(principal)"
    ),
    data = c("issp93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

