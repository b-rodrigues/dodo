# Stata 19 Structural Equation Modeling Reference Manual — Example 21
# https://www.stata.com/manuals/semexample21.pdf
#
# Group-level goodness of fit (estat ggof) on sem_2fmmby.dta

test_that("SEM Example 21: estat ggof and estat gof, stats(residuals)", {
  res <- run_manual_example(
    c(
      'use "sem_2fmmby.dta", clear',
      "sem (Peer -> peerrel1 peerrel2 peerrel3 peerrel4) (Par -> parrel1 parrel2 parrel3 parrel4), group(grade)",
      'display "EX21_GGOF"',
      "estat ggof",
      'display "EX21_GOF"',
      "estat gof, stats(residuals)"
    ),
    data = "sem_2fmmby"
  )

  expect_identical(res$status, 0L, info = res$output)
  gg <- manual_section(res, "EX21_GGOF", "EX21_GOF")
  expect_manual_output_match(gg, "Group-level fit statistics")
  expect_manual_row_approx(gg, "^\\s*1\\s+", c(134, 0.063, 0.969), tol = 3e-3, label = "ggof g1")
  expect_manual_row_approx(gg, "^\\s*2\\s+", c(251, 0.047, 0.955), tol = 3e-3, label = "ggof g2")

  gf <- manual_section(res, "EX21_GOF")
  expect_manual_row_approx(gf, "^\\s*SRMR\\s+", 0.056, tol = 3e-3, label = "overall SRMR")
  expect_manual_row_approx(gf, "^\\s*CD\\s+", 0.958, tol = 3e-3, label = "overall CD")
})
