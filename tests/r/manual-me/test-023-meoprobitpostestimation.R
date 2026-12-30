# Stata 19 Multilevel Mixed-Effects Reference Manual — meoprobit postestimation
# https://www.stata.com/manuals/memeoprobitpostestimation.pdf
#
# Worked example:
# - Example 1: Obtaining predicted probabilities and random effects (tvsfpors.dta)

test_that("ME manual 023 meoprobit postestimation: Example 1 tvsfpors.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meoprobit thk prethk cc##tv || school: || class:',
      'predict pr*',
      'display "PR_BEGIN"',
      'list class thk pr? if school==515 & (class==515101 | class==515102), sepby(class)',
      'predict re_s re_c, reffects',
      'display "RE_BEGIN"',
      'list class re_s re_c if school==515 & (class==515101 | class==515102), sepby(class)'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)

  pr <- manual_section(res, "PR_BEGIN", "RE_BEGIN")
  expect_manual_row_approx(pr, "^\\s*1464\\.\\s+", c(515101, 2, 0.1503512, 0.2416885, 0.2828209, 0.3251394), tol = 3e-3, label = "obs 1464")
  expect_manual_row_approx(pr, "^\\s*1465\\.\\s+", c(515101, 2, 0.3750887, 0.2958534, 0.2080368, 0.121021), tol = 3e-3, label = "obs 1465")
  expect_manual_row_approx(pr, "^\\s*1470\\.\\s+", c(515102, 1, 0.3318574, 0.2959802, 0.2261095, 0.1460529), tol = 3e-3, label = "obs 1470")
  expect_manual_row_approx(pr, "^\\s*1471\\.\\s+", c(515102, 2, 0.4223251, 0.2916287, 0.187929, 0.0981172), tol = 3e-3, label = "obs 1471")

  re <- manual_section(res, "RE_BEGIN")
  expect_manual_row_approx(re, "^\\s*1464\\.\\s+", c(515101, -0.0340769, 0.0390243), tol = 3e-3, label = "re 1464")
  expect_manual_row_approx(re, "^\\s*1470\\.\\s+", c(515102, -0.0340769, -0.0834322), tol = 3e-3, label = "re 1470")
})
