# Stata 19 Structural Equation Modeling Reference Manual — Example 41g
# https://www.stata.com/manuals/semexample41g.pdf
#
# Two-level multinomial logistic regression (gsem_lineup.dta)

test_that("SEM Example 41g: two-level mlogit (shared and correlated REs)", {
  res <- run_manual_example(
    c(
      'use "gsem_lineup.dta", clear',
      'display "EX41_SH"',
      "gsem (i.chosen <- i.location i.suswhite i.witmale i.violent M1[suspect]@1), mlogit",
      'display "SH_LL=" %16.8f e(ll)',
      'display "EX41_CO"',
      "gsem (2.chosen <- i.location i.suswhite i.witmale i.violent M1[suspect]) (3.chosen <- i.location i.suswhite i.witmale i.violent M2[suspect]), cov(M1[suspect]*M2[suspect]) mlogit",
      'display "CO_LL=" %16.8f e(ll)'
    ),
    data = "gsem_lineup"
  )

  expect_identical(res$status, 0L, info = res$output)

  sh <- manual_section(res, "EX41_SH", "EX41_CO")
  expect_manual_num_approx(res, "SH_LL", -6653.5671, tol = 0.5)
  expect_manual_row_approx(sh, "M1\\[suspect\\]\\)", c(0.2538014, 0.0427302), tol = 0.02, label = "sh var(M1)")

  co <- manual_section(res, "EX41_CO")
  expect_manual_num_approx(res, "CO_LL", -6651.7819, tol = 0.5)
  expect_manual_row_approx(co, "M1\\[suspect\\]\\)", c(0.2168248, 0.0549321), tol = 0.03, label = "co var(M1)")
  expect_manual_row_approx(co, "M2\\[suspect\\]\\)", c(0.2978104, 0.0527634), tol = 0.03, occurrence = 1L, label = "co var(M2)")
  expect_manual_row_approx(co, "M2\\[suspect\\]\\)", c(0.2329749, 0.0438721), tol = 0.03, occurrence = 2L, label = "co cov(M1,M2)")
})
