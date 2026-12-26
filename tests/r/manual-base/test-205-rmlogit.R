# Stata 19 Base Reference Manual — mlogit
# https://www.stata.com/manuals/rmlogit.pdf
#
# Example 1:
#   use "sysdsn1.dta"
#   tabulate insure nonwhite, chi2 col
#   mlogit insure nonwhite

test_that("mlogit: manual example output", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "tabulate insure nonwhite, chi2 col",
      "mlogit insure nonwhite"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+616")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+9\\.62")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0081")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-551\\.78348\\s+Pseudo\\s+R2\\s+=\\s+0\\.0086")
  expect_manual_output_match(res, "Indemnity\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "nonwhite\\s+\\.6608212\\s+\\.2157321\\s+3\\.06\\s+0\\.002\\s+\\.2379942\\s+1\\.083648")
  expect_manual_output_match(res, "_cons\\s+-\\.1879149\\s+\\.0937644\\s+-2\\.00\\s+0\\.045\\s+-\\.3716896\\s+-\\.0041401")
  # Exact closed-form log-odds ratio log((9*251)/(36*43)) = 0.377958462318 rounds to .3779585;
  # the manual prints .3779586 (1e-7 optimizer stopping tolerance difference).
  expect_manual_output_match(res, "nonwhite\\s+\\.377958[56]\\s+\\.407589\\s+0\\.93\\s+0\\.354\\s+-\\.420901[12]\\s+1\\.176818")
  expect_manual_output_match(res, "_cons\\s+-1\\.941934\\s+\\.1782185\\s+-10\\.90\\s+0\\.000\\s+-2\\.291236\\s+-1\\.592632")
})
