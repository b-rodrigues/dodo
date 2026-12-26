# Stata 19 Base Reference Manual — runtest
# https://www.stata.com/manuals/rruntest.pdf
#
#   use "run1.dta"
#   scatter resid year, connect(l) yline(0) title(Regression residuals)
#   runtest resid, thresh(0)
#   runtest sign, thresh(0)

test_that("runtest: manual example output", {
  res <- run_manual_example(
    c(
      'use "run1.dta", clear',
      "scatter resid year, connect(l) yline(0) title(Regression residuals) saving(resid.gph, replace)",
      "generate byte sign = resid>0",
      "runtest resid, thresh(0)",
      "runtest sign, thresh(0)",
      "graph export resid.svg, replace"
    )
    , data = c("run1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "N\\(resid <= 0\\) = 8")
  expect_manual_output_match(res, "N\\(resid > 0\\) = 8")
  expect_manual_output_match(res, "obs = 16")
  expect_manual_output_match(res, "N\\(runs\\) = 5")
  expect_manual_output_match(res, "z = -2\\.07")
  expect_manual_output_match(res, "Prob>\\|z\\| = \\.04")
  expect_manual_output_match(res, "N\\(sign <= 0\\) = 8")
  expect_manual_plot_saved(res, "resid.svg")
})

