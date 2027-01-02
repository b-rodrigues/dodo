# Stata 19 Structural Equation Modeling Reference Manual — Example 51g
# https://www.stata.com/manuals/semexample51g.pdf
#
# Latent class goodness-of-fit statistics (estat lcgof) and lcstats (gsem_lca1.dta)

test_that("SEM Example 51g: estat lcgof and lcstats", {
  res <- run_manual_example(
    c(
      'use "gsem_lca1.dta", clear',
      "gsem (accident play insurance stock <- ), logit lclass(C 2)",
      'display "EX51_G2"',
      "estat lcgof",
      "estimates store twoclass",
      "quietly gsem (accident play insurance stock <- ), logit lclass(C 1)",
      "estimates store oneclass",
      'display "EX51_G1"',
      "estat lcgof",
      "quietly gsem (accident play insurance stock <- ), logit lclass(C 3)",
      "estimates store threeclass",
      'display "EX51_G3"',
      "estat lcgof",
      'display "EX51_LCS"',
      "lcstats oneclass twoclass threeclass",
      "lcstats oneclass twoclass threeclass, aic bic split"
    ),
    data = "gsem_lca1"
  )

  expect_identical(res$status, 0L, info = res$output)

  g2 <- manual_section(res, "EX51_G2", "EX51_G1")
  expect_manual_row_approx(g2, "chi2_ms\\(6\\)", 2.720, tol = 0.05, label = "2-class G2")
  expect_manual_row_approx(g2, "^\\s*AIC\\s+", 1026.935, tol = 0.1, label = "2-class AIC")
  expect_manual_row_approx(g2, "^\\s*BIC\\s+", 1057.313, tol = 0.1, label = "2-class BIC")

  g1 <- manual_section(res, "EX51_G1", "EX51_G3")
  expect_manual_row_approx(g1, "chi2_ms\\(11\\)", 81.084, tol = 0.2, label = "1-class G2")

  g3 <- manual_section(res, "EX51_G3", "EX51_LCS")
  expect_manual_row_approx(g3, "chi2_ms\\(1\\)", 0.387, tol = 0.05, label = "3-class G2")

  lcs <- manual_section(res, "EX51_LCS")
  expect_manual_output_match(lcs, "oneclass")
  expect_manual_output_match(lcs, "twoclass")
  expect_manual_output_match(lcs, "threeclass")
  expect_manual_row_approx(lcs, "^\\s*twoclass\\s+", c(2, 216, -504.47, 9, 0.7193), tol = 0.1, label = "lcstats twoclass")
})
