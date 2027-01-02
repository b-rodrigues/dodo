# Stata 19 Structural Equation Modeling Reference Manual — Example 22
# https://www.stata.com/manuals/semexample22.pdf
#
# Testing parameter equality across groups (estat ginvariant)

test_that("SEM Example 22: estat ginvariant", {
  res <- run_manual_example(
    c(
      'use "sem_2fmmby.dta", clear',
      "sem (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4), group(grade)",
      "estat ginvariant"
    ),
    data = "sem_2fmmby"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tests for group invariance of parameters")
  expect_manual_row_approx(res, "var\\(e\\.parr.*2\\)", c(14.190, 1, 0.0002), tol = 0.2, label = "Wald var(e.parrel2)")
  expect_manual_row_approx(res, "var\\(Peer\\)", c(4.583, 1, 0.0323), tol = 0.1, label = "Wald var(Peer)")
  expect_manual_row_approx(res, "cov\\(Peer,Par\\)", c(0.780, 1, 0.3772), tol = 0.05, label = "Wald cov(Peer,Par)")
})
