# Stata 19 Structural Equation Modeling Reference Manual — Example 20
# https://www.stata.com/manuals/semexample20.pdf
#
# Two-factor measurement model by group (sem_2fmmby.dta)

test_that("SEM Example 20: pooled and group() two-factor CFA", {
  res <- run_manual_example(
    c(
      'use "sem_2fmmby.dta", clear',
      "ssd describe",
      "notes",
      'display "EX20_POOL"',
      "sem (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4)",
      'display "P_LL=" %16.8f e(ll)',
      'display "P_CHI2=" %12.4f e(chi2_ms)',
      'display "P_DF=" e(df_ms)',
      'display "EX20_GRP"',
      "sem (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4), group(grade)",
      'display "G_LL=" %16.8f e(ll)',
      'display "G_CHI2=" %12.4f e(chi2_ms)',
      'display "G_DF=" e(df_ms)',
      'display "G_P=" %12.6f e(p_ms)',
      'display "G_NG=" e(N_groups)'
    ),
    data = "sem_2fmmby"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "P_LL", -5558.6017, tol = 0.05)
  expect_manual_num_approx(res, "P_CHI2", 28.19, tol = 0.1)
  expect_manual_num_approx(res, "P_DF", 19, tol = 0)

  g <- manual_section(res, "EX20_GRP")
  expect_manual_num_approx(res, "G_LL", -5542.6774, tol = 0.05)
  expect_manual_num_approx(res, "G_CHI2", 61.91, tol = 0.1)
  expect_manual_num_approx(res, "G_DF", 50, tol = 0)
  expect_manual_num_approx(res, "G_P", 0.1204, tol = 5e-3)
  expect_manual_num_approx(res, "G_NG", 2, tol = 0)
  expect_manual_row_approx(g, "mean\\(Peer\\)", c(0.3296841, 0.1570203), tol = 5e-3, occurrence = 2L, label = "g2 mean(Peer)")
  expect_manual_row_approx(g, "mean\\(Par\\)", c(-0.0512439, 0.0818255), tol = 5e-3, occurrence = 2L, label = "g2 mean(Par)")
  expect_manual_row_approx(g, "var\\(Peer\\)", c(2.039297, 0.3784544), tol = 2e-2, occurrence = 1L, label = "g1 var(Peer)")
  expect_manual_row_approx(g, "var\\(Peer\\)", c(1.307976, 0.2061581), tol = 2e-2, occurrence = 2L, label = "g2 var(Peer)")
})
