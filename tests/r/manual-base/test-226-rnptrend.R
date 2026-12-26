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
  expect_manual_output_match(res, "_pm_1\\s+\\.003\\s+lower\\s+97435\\s+100000\\s+\\.9744\\s+\\.0005\\s+\\.9734\\s+\\.9753")
  expect_manual_output_match(res, "upper\\s+2959\\s+100000\\s+\\.0296\\s+\\.0005\\s+\\.0285\\s+\\.0307")
  expect_manual_output_match(res, "two-sided\\s+\\.0592\\s+\\.0007\\s+\\.0577\\s+\\.0606")
  expect_manual_output_match(res, "Exact prob\\s+=\\s+0\\.0592\\s+\\(100,000 Monte Carlo permutations\\)")
})

