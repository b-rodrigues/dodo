# Stata 19 Structural Equation Modeling Reference Manual — Example 50g
# https://www.stata.com/manuals/semexample50g.pdf
#
# Latent class model (gsem_lca1.dta): gsem lclass(C 2), estat lcmean, estat lcprob, predict classposteriorpr

test_that("SEM Example 50g: latent class model (2 classes, binary logit)", {
  res <- run_manual_example(
    c(
      'use "gsem_lca1.dta", clear',
      'display "EX50_FIT"',
      "gsem (accident play insurance stock <- ), logit lclass(C 2)",
      'display "EX50_LL=" %16.8f e(ll)',
      'display "EX50_N=" e(N)',
      'display "EX50_LCM"',
      "estat lcmean",
      'display "EX50_LCP"',
      "estat lcprob",
      "predict classpost*, classposteriorpr",
      'display "EX50_L1"',
      "list in 1, abbrev(10)",
      "generate expclass = 1 + (classpost2>0.5)",
      "tabulate expclass"
    ),
    data = "gsem_lca1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX50_N", 216, tol = 0)
  expect_manual_num_approx(res, "EX50_LL", -504.46767, tol = 0.05)

  lcm <- manual_section(res, "EX50_LCM", "EX50_LCP")
  expect_manual_row_approx(lcm, "^\\s*accident\\s+", c(0.7135879, 0.0403588), tol = 1e-2, occurrence = 1L, label = "c1 accident")
  expect_manual_row_approx(lcm, "^\\s*stock\\s+", c(0.1323726, 0.0383331), tol = 1e-2, occurrence = 1L, label = "c1 stock")
  expect_manual_row_approx(lcm, "^\\s*stock\\s+", c(0.769132, 0.0952072), tol = 2e-2, occurrence = 2L, label = "c2 stock")

  lcp <- manual_section(res, "EX50_LCP", "EX50_L1")
  expect_manual_row_approx(lcp, "^\\s*1\\s+", c(0.7207539, 0.0580926), tol = 2e-2, label = "lcprob c1")
  expect_manual_row_approx(lcp, "^\\s*2\\s+", c(0.2792461, 0.0580926), tol = 2e-2, label = "lcprob c2")
})
