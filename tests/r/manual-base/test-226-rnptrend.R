# Stata 19 Base Reference Manual — nptrend
# https://www.stata.com/manuals/rnptrend.pdf
#
#   use "migraine.dta"
#   tabulate dose relief, row nokey
#   nptrend relief, group(dose) carmitage
#   nptrend relief, group(dose) carmitage exact
#   nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))

test_that("nptrend: manual example output", {
  res <- run_manual_example(
    c(
      "use \"migraine.dta\"",
      "tabulate dose relief, row nokey",
      "nptrend relief, group(dose) carmitage",
      "nptrend relief, group(dose) carmitage exact",
      "nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))"
    )
    , data = c("migraine")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Statistic\\s+=\\s+\\.003")
  expect_manual_output_match(res, "Std\\. err\\.\\s+=\\s+\\.0015476")
  expect_manual_output_match(res, "z\\s+=\\s+1\\.939")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s+=\\s+0\\.0526")
  expect_manual_output_match(res, "chi2\\(2\\)\\s+=\\s+5\\.45")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0656")
  # Approx: exact deterministic Cochran-Armitage stats match above; Monte Carlo permutation
  # counts/p-values differ slightly due to Stata's proprietary RNG stream.
  # Tolerance is ~7*MC SE on proportions (SE ~ 0.0005-0.0007 at reps=100,000).
  expect_manual_row_approx(res, "^\\s*_pm_1\\s+\\.003\\s+lower\\s+", c(97435, 100000, 0.9744, 0.0005, 0.9734, 0.9753), tol = c(500, 0, 0.005, 0.001, 0.005, 0.005), label = "MC lower")
  expect_manual_row_approx(res, "^\\s*upper\\s+", c(2959, 100000, 0.0296, 0.0005, 0.0285, 0.0307), tol = c(500, 0, 0.005, 0.001, 0.005, 0.005), label = "MC upper")
  expect_manual_row_approx(res, "^\\s*two-sided\\s+", c(0.0592, 0.0007, 0.0577, 0.0606), tol = c(0.005, 0.001, 0.005, 0.005), label = "MC two-sided")
  expect_manual_row_approx(res, "Exact prob\\s+=\\s*", c(0.0592), tol = 0.005, label = "MC exact prob")
})

