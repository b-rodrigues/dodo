# Stata 19 Structural Equation Modeling Reference Manual — Example 23
# https://www.stata.com/manuals/semexample23.pdf
#
# Specifying parameter constraints across groups: ginvariant(all), byparm, overrides

test_that("SEM Example 23: ginvariant(all) with group-specific variance overrides", {
  res <- run_manual_example(
    c(
      'use "sem_2fmmby.dta", clear',
      "sem (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4), group(grade) ginvariant(all) byparm var(1: e.parrel2@v1) var(2: e.parrel2@v2) var(1: Peer@v3) var(2: Peer@v4)",
      'display "EX23_LL=" %16.8f e(ll)',
      'display "EX23_CHI2=" %12.4f e(chi2_ms)',
      'display "EX23_DF=" e(df_ms)',
      'display "EX23_P=" %12.6f e(p_ms)'
    ),
    data = "sem_2fmmby"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX23_LL", -5549.3501, tol = 0.05)
  expect_manual_num_approx(res, "EX23_CHI2", 75.25, tol = 0.15)
  expect_manual_num_approx(res, "EX23_DF", 61, tol = 0)
  expect_manual_num_approx(res, "EX23_P", 0.1037, tol = 5e-3)
  i_ep2 <- grep("var\\(e\\.parrel2\\)", res$lines)[1]
  i_vp <- grep("var\\(Peer\\)", res$lines)[1]
  ep2 <- list(lines = res$lines[i_ep2:min(i_ep2 + 3L, length(res$lines))], output = paste(res$lines[i_ep2:min(i_ep2 + 3L, length(res$lines))], collapse = "\n"))
  vp <- list(lines = res$lines[i_vp:min(i_vp + 3L, length(res$lines))], output = paste(res$lines[i_vp:min(i_vp + 3L, length(res$lines))], collapse = "\n"))
  expect_manual_row_approx(ep2, "^\\s*1\\s+", c(0.9603043, 0.13383), tol = 1e-2, label = "g1 var(e.parrel2)")
  expect_manual_row_approx(ep2, "^\\s*2\\s+", c(1.799668, 0.1747351), tol = 1e-2, label = "g2 var(e.parrel2)")
  expect_manual_row_approx(vp, "^\\s*1\\s+", c(1.951555, 0.3387796), tol = 2e-2, label = "g1 var(Peer)")
  expect_manual_row_approx(vp, "^\\s*2\\s+", c(1.361431, 0.2122853), tol = 2e-2, label = "g2 var(Peer)")
})
