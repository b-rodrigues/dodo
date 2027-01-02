# Stata 19 Multivariate Statistics Reference Manual — mvpca
# https://www.stata.com/manuals/mvpca.pdf
# Commands extracted faithfully from the manual examples (17 commands).

test_that("MV manual mvpca: examples", {
  res <- run_manual_example(
    c(
      "use \"audiometric.dta\"",
      "correlate lft* rght*",
      "summarize lft* rght*, sep(4)",
      "pca lft* rght*",
      "pca lft* rght*, components(4)",
      "pca l* r*, comp(2) vce(normal)",
      "estat vce",
      "testparm lft* rght*, equal eq(Comp1)",
      "pca, novce",
      "mvtest normality lft* rght*, stats(all)",
      "pca l* r*, comp(4) covariance",
      "correlate lft*, cov",
      "matrix Cfull = r(C)",
      "pcamat Cfull, comp(2) n(100) names(lft500 lft1000 lft2000 lft4000)",
      "matrix Clow = (41.0707, 37.7273, 57.3232, 28.1313, 44.4444, 119.697, 32.101, 40.8333, 91.2121, 384.775)",
      "pcamat Clow, comp(2) shape(lower) n(100) names(lft500 lft1000 lft2000 lft4000)"
    ),
    data = c("audiometric")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Comp1\\b", c(3.929005, 2.310684, 0.4911, 0.4911), tol = 1e-3, occurrence = 1)
  expect_manual_output_match(res, "chi2\\(\\s*7\\)\\s*=\\s*7\\.56")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.3729")
})

