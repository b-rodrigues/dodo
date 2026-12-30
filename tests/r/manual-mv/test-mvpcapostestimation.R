# Stata 19 Multivariate Statistics Reference Manual — mvpcapostestimation
# https://www.stata.com/manuals/mvpcapostestimation.pdf
# Commands extracted faithfully from the manual examples (23 commands).

test_that("MV manual mvpcapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"audiometric.dta\"",
      "pca l* r*, comp(4)",
      "estat loadings, cnorm(eigen)",
      "estat residual, fit format(%7.3f)",
      "estat smc",
      "estat anti, nocov format(%7.3f)",
      "estat kmo",
      "screeplot, mean",
      "screeplot, ci",
      "loadingplot",
      "loadingplot, comp(3) combined",
      "rotate",
      "rotate, comp(3)",
      "rotate, oblimin oblique",
      "pca, norotated",
      "loadingplot, norotated",
      "estat rotatecompare",
      "rotate, clear",
      "predict pc1",
      "egen std_lft500   = std(lft500)",
      "egen std_lft1000 = std(lft1000)",
      "egen std_rght4000 = std(rght4000)",
      "predict f_1-f_8, fit"
    ),
    data = c("audiometric")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

