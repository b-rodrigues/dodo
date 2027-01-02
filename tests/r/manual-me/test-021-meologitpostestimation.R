# Stata 19 Multilevel Mixed-Effects Reference Manual — meologit postestimation
# https://www.stata.com/manuals/memeologitpostestimation.pdf
#
# Worked example:
# - Example 1: Obtaining predicted probabilities and random effects (tvsfpors.dta)

test_that("ME manual 021 meologit postestimation: Example 1 tvsfpors.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'meologit thk prethk cc##tv || school: || class:',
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
  expect_manual_row_approx(pr, "^\\s*1464\\.\\s+", c(515101, 2, 0.1485538, 0.2354556, 0.2915916, 0.3243991), tol = 3e-3, label = "obs 1464")
  expect_manual_row_approx(pr, "^\\s*1465\\.\\s+", c(515101, 2, 0.372757, 0.3070787, 0.1966117, 0.1235526), tol = 3e-3, label = "obs 1465")
  expect_manual_row_approx(pr, "^\\s*1470\\.\\s+", c(515102, 1, 0.3251654, 0.3074122, 0.2193101, 0.1481123), tol = 3e-3, label = "obs 1470")
  expect_manual_row_approx(pr, "^\\s*1471\\.\\s+", c(515102, 2, 0.4202843, 0.3011963, 0.1749344, 0.103585), tol = 3e-3, label = "obs 1471")

  re <- manual_section(res, "RE_BEGIN")
  expect_manual_row_approx(re, "^\\s*1464\\.\\s+", c(515101, -0.0473739, 0.0633081), tol = 3e-3, label = "re 1464")
  expect_manual_row_approx(re, "^\\s*1470\\.\\s+", c(515102, -0.0473739, -0.1354929), tol = 3e-3, label = "re 1470")
})
