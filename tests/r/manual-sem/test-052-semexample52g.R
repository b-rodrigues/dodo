# Stata 19 Structural Equation Modeling Reference Manual — Example 52g
# https://www.stata.com/manuals/semexample52g.pdf
#
# Latent profile model (gsem_lca2.dta): lclass(C 2..5), lcstats, lcinvariant(none) covstructure(e._OEn, unstructured)

test_that("SEM Example 52g: latent profile model and lcstats", {
  res <- run_manual_example(
    c(
      'use "gsem_lca2.dta", clear',
      'display "EX52_C2"',
      "gsem (glucose insulin sspg <- _cons), lclass(C 2)",
      'display "C2_LL=" %16.8f e(ll)',
      "estimates store c2inv",
      "gsem (glucose insulin sspg <- _cons), lclass(C 3)",
      "estimates store c3inv",
      "gsem (glucose insulin sspg <- _cons), lclass(C 4) startvalues(randomid, draws(5) seed(15)) emopts(iter(20))",
      "estimates store c4inv",
      "gsem (glucose insulin sspg <- _cons), lclass(C 5) startvalues(randomid, draws(5) seed(15)) emopts(iter(20))",
      "estimates store c5inv",
      'display "EX52_LCS"',
      "lcstats c2inv c3inv c4inv c5inv, noshownames results(k_classes ll rank aic bic df p_lmr)",
      'display "EX52_UN"',
      "gsem (glucose insulin sspg <- _cons), lclass(C 3) lcinvariant(none) covstructure(e._OEn, unstructured)",
      'display "UN_LL=" %16.8f e(ll)',
      "predict cpost*, classposteriorpr",
      "egen max = rowmax(cpost*)",
      "generate predclass = 1 if cpost1==max",
      "replace predclass = 2 if cpost2==max",
      "replace predclass = 3 if cpost3==max",
      "tabulate cclass predclass, col"
    ),
    data = "gsem_lca2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "C2_LL", -1702.5542, tol = 0.2)
  expect_manual_num_approx(res, "UN_LL", -1536.6409, tol = 1.0)
  lcs <- manual_section(res, "EX52_LCS", "EX52_UN")
  expect_manual_row_approx(lcs, "^\\s*2\\s+", c(-1702.55, 10, 3425.11, 3454.88), tol = 1.0, label = "c2inv")
  expect_manual_row_approx(lcs, "^\\s*3\\s+", c(-1653.24, 14, 3334.48, 3376.15, 4), tol = 2.0, label = "c3inv")
  c3_line <- grep("^\\s*3\\s+", lcs$lines, value = TRUE)
  expect_true(length(c3_line) >= 1L)
  c3_nums <- as.numeric(regmatches(c3_line[1], gregexpr("-?[0-9]+\\.?[0-9]*", c3_line[1]))[[1]])
  p_lmr_c3 <- tail(c3_nums, 1)
  expect_true(is.finite(p_lmr_c3) && p_lmr_c3 >= 0 && p_lmr_c3 <= 1, info = paste("c3 line:", c3_line[1]))
})
