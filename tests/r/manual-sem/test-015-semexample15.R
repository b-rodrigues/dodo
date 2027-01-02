# Stata 19 Structural Equation Modeling Reference Manual — Example 15
# https://www.stata.com/manuals/semexample15.pdf
#
# Higher-order CFA (sem_hcfa1.dta)

test_that("SEM Example 15: higher-order CFA", {
  res <- run_manual_example(
    c(
      'use "sem_hcfa1.dta", clear',
      "ssd describe",
      "notes",
      "sem (Phys -> phyab1 phyab2 phyab3 phyab4) (Appear -> appear1 appear2 appear3 appear4) (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4) (Nonacad -> Phys Appear Peer Par)",
      'display "EX15_LL=" %16.8f e(ll)',
      'display "EX15_CHI2=" %12.4f e(chi2_ms)',
      'display "EX15_DF=" e(df_ms)',
      'display "EX15_P=" %12.6f e(p_ms)'
    ),
    data = "sem_hcfa1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX15_LL", -7584.7881, tol = 0.05)
  expect_manual_num_approx(res, "EX15_CHI2", 219.48, tol = 0.2)
  expect_manual_num_approx(res, "EX15_DF", 100, tol = 0)
  expect_manual_num_approx(res, "EX15_P", 0.0000, tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Nonacad\\s+", c(2.202491, 0.3975476, 5.54), tol = 1e-2, occurrence = 2L, label = "Appear<-Nonacad")
  expect_manual_row_approx(res, "^\\s*Nonacad\\s+", c(1.448035, 0.2921383, 4.96), tol = 1e-2, occurrence = 3L, label = "Peer<-Nonacad")
  expect_manual_row_approx(res, "^\\s*Nonacad\\s+", c(0.569956, 0.1382741, 4.12), tol = 1e-2, occurrence = 4L, label = "Par<-Nonacad")
  expect_manual_row_approx(res, "var\\(Nonacad\\)", c(0.3858166, 0.1237638), tol = 1e-2, label = "var(Nonacad)")
})
