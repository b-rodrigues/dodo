# Stata 19 Multivariate Statistics Reference Manual — mvdiscrim
# https://www.stata.com/manuals/mvdiscrim.pdf
# Commands extracted faithfully from the manual examples (5 commands).

test_that("MV manual mvdiscrim: examples", {
  res <- run_manual_example(
    c(
      "use \"lawnmower2.dta\"",
      "discrim lda lotsize income, group(owner)",
      "estat classtable, loo nopriors",
      "estat list, class(loo) probabilities(loo) misclassified",
      "estat loadings, standardized unstandardized"
    ),
    data = c("lawnmower2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

