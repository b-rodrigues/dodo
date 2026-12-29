# Stata 19 Finite Mixture Models Reference Manual — estat lcmean
# https://www.stata.com/manuals/fmmestatlcmean.pdf
#
# Verifies estat lcmean, nose, post, r()/e() stored results, marginsplot,
# and collect: prefix support.

test_that("FMM manual 023 estat lcmean: options, stored results, post, and marginsplot", {
  res <- run_manual_example(
    c(
      'use "mus03sub.dta", clear',
      "quietly fmm 3: regress lmedexp income c.age##c.age totchr i.sex",
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"',
      'display "R_N=" %16.12g r(N)',
      'display "R_TITLE=" r(title)',
      'display "R_B1=" %16.12g el(r(b),1,1)',
      'display "R_B2=" %16.12g el(r(b),1,2)',
      'display "R_B3=" %16.12g el(r(b),1,3)',
      'display "R_V11=" %16.12g el(r(V),1,1)',
      'display "R_TAB_COLS=" %16.12g colsof(r(table))',
      'marginsplot, name(mp_lcm, replace)',
      'graph export "mp_lcm.svg", replace',
      'display "NOSE_BEGIN"',
      "estat lcmean, nose",
      'display "NOSE_END"',
      "collect clear",
      "collect: estat lcmean, nose",
      "estat lcmean, post",
      'display "E_N=" %16.12g e(N)',
      'display "E_TITLE=" e(title)',
      'display "E_PROP=" e(properties)',
      'display "E_B1=" %16.12g el(e(b),1,1)',
      'display "E_V11=" %16.12g el(e(V),1,1)'
    ),
    data = "mus03sub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_N"), 2955)
  expect_manual_output_match(list(lines = manual_tag(res, "R_TITLE"), output = manual_tag(res, "R_TITLE")),
                             "Latent class marginal means")
  expect_manual_num_approx(res, "R_B1", 7.185846, tol = 5e-3)
  expect_manual_num_approx(res, "R_B2", 8.143981, tol = 5e-3)
  expect_manual_num_approx(res, "R_B3", 10.15809, tol = 5e-3)
  expect_manual_num_approx(res, "R_V11", 0.1572402^2, tol = 1e-3)
  expect_equal(manual_num(res, "R_TAB_COLS"), 3)
  expect_manual_plot_saved(res, "mp_lcm.svg")

  nose <- manual_section(res, "NOSE_BEGIN", "NOSE_END")
  expect_false(any(grepl("std\\. err\\.", nose$lines)))

  expect_equal(manual_num(res, "E_N"), 2955)
  expect_identical(manual_tag(res, "E_PROP"), "b V")
  expect_manual_num_approx(res, "E_B1", 7.185846, tol = 5e-3)
  expect_manual_num_approx(res, "E_V11", 0.1572402^2, tol = 1e-3)
})
