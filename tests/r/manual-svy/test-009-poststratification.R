# Stata 19 Survey Data Reference Manual — Poststratification
# https://www.stata.com/manuals/svypoststratification.pdf
#
# Example 1: Poststratified mean on poststrata.dta vs unadjusted SRS with FPC,
# plus verified R survey::postStratify oracle.

test_that("poststratification manual 009: example 1 poststrata.dta with and without poststratification", {
  res <- run_manual_example(
    c(
      'use "poststrata.dta", clear',
      'display "PS_SET"',
      "svyset, poststrata(type) postweight(postwgt) fpc(fpc)",
      'display "PS_MEAN"',
      "svy: mean totexp",
      'display "PS_NPS=" e(N_poststrata)',
      'display "PS_POP=" %16.4f e(N_pop)',
      'display "PS_B=" %16.10g _b[totexp]',
      'display "PS_SE=" %16.10g _se[totexp]',
      'display "NO_PS_SET"',
      "svyset, fpc(fpc)",
      'display "NO_PS_MEAN"',
      "svy: mean totexp",
      'display "NOP_POP=" %16.4f e(N_pop)',
      'display "NOP_B=" %16.10g _b[totexp]',
      'display "NOP_SE=" %16.10g _se[totexp]'
    ),
    data = "poststrata"
  )
  expect_identical(res$status, 0L, info = res$output)

  pss <- manual_section(res, "PS_SET", "PS_MEAN")
  expect_manual_output_match(pss, "Poststrata:\\s+type")
  expect_manual_output_match(pss, "Post\\. pop\\. sizes:\\s+postwgt")

  psm <- manual_section(res, "PS_MEAN", "NO_PS_SET")
  expect_manual_output_match(psm, "N\\. of poststrata\\s+=\\s+2")
  expect_manual_num_approx(psm, "PS_POP", 1300, tol = 1e-4)
  expect_manual_row_approx(psm, "^\\s*totexp\\s+", c(40.11513, 1.163498, 37.77699, 42.45327), tol = 1e-3)

  npsm <- manual_section(res, "NO_PS_MEAN")
  expect_manual_num_approx(npsm, "NOP_POP", 50, tol = 1e-4)
  expect_manual_row_approx(npsm, "^\\s*totexp\\s+", c(39.7254, 2.221747, 35.26063, 44.19017), tol = 1e-3)
})

test_that("poststratification manual 009: R survey::postStratify oracle", {
  dp <- load_svy_dta("poststrata")
  desp <- survey::svydesign(id = ~1, fpc = ~fpc, data = dp)
  pop_types <- unique(dp[, c("type", "postwgt")])
  names(pop_types) <- c("type", "Freq")
  desp_ps <- survey::postStratify(desp, ~type, pop_types)
  mps <- survey::svymean(~totexp, desp_ps)
  m0 <- survey::svymean(~totexp, desp)

  res <- run_manual_example(
    c(
      'use "poststrata.dta", clear',
      "svyset, poststrata(type) postweight(postwgt) fpc(fpc)",
      "svy: mean totexp",
      'display "R_PS_B=" %16.10g _b[totexp]',
      'display "R_PS_SE=" %16.10g _se[totexp]',
      "svyset, fpc(fpc)",
      "svy: mean totexp",
      'display "R_0_B=" %16.10g _b[totexp]',
      'display "R_0_SE=" %16.10g _se[totexp]'
    ),
    data = "poststrata"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_PS_B", as.numeric(coef(mps)), tol = 1e-6)
  expect_manual_num_approx(res, "R_PS_SE", as.numeric(survey::SE(mps)), tol = 1e-6)
  expect_manual_num_approx(res, "R_0_B", as.numeric(coef(m0)), tol = 1e-6)
  expect_manual_num_approx(res, "R_0_SE", as.numeric(survey::SE(m0)), tol = 1e-6)
})
