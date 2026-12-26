# Stata 19 Base Reference Manual — zioprobit postestimation
# https://www.stata.com/manuals/rzioprobitpostestimation.pdf
#
# All runnable offline example commands from the manual use tobacco.dta
# (15,000 observations):
#
# Example 1: Average marginal effects on probability of nonparticipation
#   use https://www.stata-press.com/data/r19/tobacco
#   zioprobit tobacco education income i.female age, ///
#       inflate(education income i.parent age i.female i.religion)
#   margins, predict(pnpar) dydx(female) at(education = 17 parent = 1)
#
# Example 2: Predicted probabilities of zero-valued outcomes
#   margins, predict(pnpar) at(income = (1/6)) noatlegend
#   margins, predict(pjoint1 outcome(0)) at(income = (1/6)) noatlegend
#   margins, predict(outcome(0)) at(income = (1/6)) noatlegend
#
# Note: Example 2c prints "(output omitted)" in the manual and states that it
# equals the sum of Pr(nonparticipation) and Pr(tobacco=0, participation=1).
#
# The predict section also documents pnpar/ppar/pjoint1/pcond1/pmargin/ps/pns/
# xb/xbinfl/stdp/stdpinfl/scores (without printed example tables); we check
# the core predict(pnpar) availability separately so its gap stays visible.

test_that("zioprobitpostestimation: example 1 average marginal effects on nonparticipation", {
  res <- run_manual_example(
    c(
      'use "tobacco.dta", clear',
      "zioprobit tobacco education income i.female age, inflate(education income i.parent age i.female i.religion)",
      "margins, predict(pnpar) dydx(female) at(education = 17 parent = 1)",
      'display "R_N=" r(N)',
      'display "R_B=" r(b)[1,1]',
      'display "R_V=" r(V)[1,1]',
      'display "R_SE=" sqrt(r(V)[1,1])'
    ),
    data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header lines printed in Example 1.
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s*=\\s*15,000")
  expect_manual_output_match(res, "Model\\s+VCE:\\s+OIM")
  expect_manual_output_match(res, "Expression:\\s+Pr\\(nonparticipation\\),\\s+predict\\(pnpar\\)")
  expect_manual_output_match(res, "dy/dx\\s+wrt:\\s+1\\.female")
  expect_manual_output_match(res, "At:\\s+education\\s*=\\s*17")
  expect_manual_output_match(res, "^\\s*parent\\s*=\\s*1\\s*$")
  expect_manual_output_match(res, "Delta-method")
  expect_manual_output_match(res, "^\\s*female\\s*$")

  # Coefficient row (dy/dx, std. err., z, P>|z|, [95% conf. interval]).
  expect_manual_row_approx(
    res,
    "^\\s*Female\\s+",
    c(0.0855995, 0.0100239, 8.54, 0.000, 0.0659531, 0.105246),
    tol = c(1e-6, 1e-6, 1e-2, 5e-4, 1e-6, 1e-6),
    label = "Example 1 female AME"
  )
  expect_manual_output_match(res, "Note:\\s+dy/dx\\s+for\\s+factor\\s+levels\\s+is\\s+the\\s+discrete\\s+change\\s+from\\s+the\\s+base\\s+level\\.")

  # Stored r() results.
  expect_equal(manual_num(res, "R_N"), 15000)
  expect_equal(manual_num(res, "R_B"), 0.0855995, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_SE"), 0.0100239, tolerance = 1e-6)
  expect_equal(manual_num(res, "R_V"), 0.0100239^2, tolerance = 1e-7)
})

test_that("zioprobitpostestimation: example 2 predicted probabilities of zero outcomes", {
  res <- run_manual_example(
    c(
      'use "tobacco.dta", clear',
      "zioprobit tobacco education income i.female age, inflate(education income i.parent age i.female i.religion)",
      "margins, predict(pnpar) at(income = (1/6)) noatlegend",
      'display "PNPAR_N=" r(N)',
      'display "PNPAR_COLS=" colsof(r(b))',
      'display "PNPAR_1=" r(b)[1,1]',
      'display "PNPAR_2=" r(b)[1,2]',
      'display "PNPAR_3=" r(b)[1,3]',
      'display "PNPAR_4=" r(b)[1,4]',
      'display "PNPAR_5=" r(b)[1,5]',
      'display "PNPAR_6=" r(b)[1,6]',
      'display "PNPAR_SE1=" sqrt(r(V)[1,1])',
      'display "PNPAR_SE6=" sqrt(r(V)[6,6])',
      "margins, predict(pjoint1 outcome(0)) at(income = (1/6)) noatlegend",
      'display "PJ_N=" r(N)',
      'display "PJ_COLS=" colsof(r(b))',
      'display "PJ_1=" r(b)[1,1]',
      'display "PJ_2=" r(b)[1,2]',
      'display "PJ_3=" r(b)[1,3]',
      'display "PJ_4=" r(b)[1,4]',
      'display "PJ_5=" r(b)[1,5]',
      'display "PJ_6=" r(b)[1,6]',
      'display "PJ_SE1=" sqrt(r(V)[1,1])',
      'display "PJ_SE6=" sqrt(r(V)[6,6])',
      "margins, predict(outcome(0)) at(income = (1/6)) noatlegend",
      'display "PM_N=" r(N)',
      'display "PM_COLS=" colsof(r(b))',
      'display "PM_1=" r(b)[1,1]',
      'display "PM_2=" r(b)[1,2]',
      'display "PM_3=" r(b)[1,3]',
      'display "PM_4=" r(b)[1,4]',
      'display "PM_5=" r(b)[1,5]',
      'display "PM_6=" r(b)[1,6]'
    ),
    data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # noatlegend should suppress the `_at:` legend lines.
  expect_false(
    any(grepl("_at:\\s*income\\s*=", res$lines)),
    info = paste("noatlegend did not suppress _at legend\n--- Dodo output ---\n", res$output)
  )

  # Example 2a: margins, predict(pnpar) at(income = (1/6)) noatlegend
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s*=\\s*15,000")
  expect_manual_output_match(res, "Expression:\\s+Pr\\(nonparticipation\\),\\s+predict\\(pnpar\\)")

  pnpar_rows <- list(
    c(0.1727928, 0.0056963, 30.33, 0.000, 0.1616283, 0.1839573),
    c(0.1944564, 0.0055236, 35.20, 0.000, 0.1836304, 0.2052824),
    c(0.2176787, 0.0052981, 41.09, 0.000, 0.2072945, 0.2280629),
    c(0.2424141, 0.0050413, 48.09, 0.000, 0.2325333, 0.2522948),
    c(0.2685948, 0.0047857, 56.12, 0.000, 0.259215,  0.2779745),
    c(0.2961309, 0.0045767, 64.70, 0.000, 0.2871607, 0.3051011)
  )
  for (i in seq_along(pnpar_rows)) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\s+", i),
      pnpar_rows[[i]],
      tol = c(1e-6, 1e-6, 1e-2, 5e-4, 1e-6, 1e-6),
      label = sprintf("Example 2a pnpar _at=%d", i)
    )
  }
  expect_equal(manual_num(res, "PNPAR_N"), 15000)
  expect_equal(manual_num(res, "PNPAR_COLS"), 6)
  for (i in seq_along(pnpar_rows)) {
    expect_equal(manual_num(res, paste0("PNPAR_", i)), pnpar_rows[[i]][1], tolerance = 1e-6)
  }
  expect_equal(manual_num(res, "PNPAR_SE1"), 0.0056963, tolerance = 1e-6)
  expect_equal(manual_num(res, "PNPAR_SE6"), 0.0045767, tolerance = 1e-6)

  # Example 2b: margins, predict(pjoint1 outcome(0)) at(income = (1/6)) noatlegend
  expect_manual_output_match(res, "Expression:\\s+Pr\\(tobacco=0,\\s+participation=1\\),\\s+predict\\(pjoint1\\s+outcome\\(0\\)\\)")

  pjoint_rows <- list(
    c(0.5595131, 0.0040167, 139.30, 0.000, 0.5516405, 0.5673856),
    c(0.5080066, 0.0037793, 134.42, 0.000, 0.5005993, 0.5154139),
    c(0.4558656, 0.0035553, 128.22, 0.000, 0.4488975, 0.4628338),
    c(0.4029089, 0.0033683, 119.62, 0.000, 0.3963072, 0.4095106),
    c(0.3485692, 0.0032481, 107.32, 0.000, 0.3422031, 0.3549352),
    c(0.2929155, 0.00317,    92.40, 0.000, 0.2867023, 0.2991287)
  )
  for (i in seq_along(pjoint_rows)) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\s+", i),
      pjoint_rows[[i]],
      tol = c(1e-6, 1e-6, 2e-2, 5e-4, 1e-6, 1e-6),
      label = sprintf("Example 2b pjoint1(0) _at=%d", i)
    )
  }
  expect_equal(manual_num(res, "PJ_N"), 15000)
  expect_equal(manual_num(res, "PJ_COLS"), 6)
  for (i in seq_along(pjoint_rows)) {
    expect_equal(manual_num(res, paste0("PJ_", i)), pjoint_rows[[i]][1], tolerance = 1e-6)
  }
  expect_equal(manual_num(res, "PJ_SE1"), 0.0040167, tolerance = 1e-6)
  expect_equal(manual_num(res, "PJ_SE6"), 0.00317, tolerance = 1e-6)

  # Example 2c: margins, predict(outcome(0)) at(income = (1/6)) noatlegend
  # Manual states this equals Pr(nonparticipation) + Pr(tobacco=0, participation=1).
  expect_manual_output_match(res, "Expression:\\s+Pr\\(tobacco=0\\),\\s+predict\\(outcome\\(0\\)\\)")
  expect_equal(manual_num(res, "PM_N"), 15000)
  expect_equal(manual_num(res, "PM_COLS"), 6)
  for (i in 1:6) {
    exp_sum <- pnpar_rows[[i]][1] + pjoint_rows[[i]][1]
    expect_equal(manual_num(res, paste0("PM_", i)), exp_sum, tolerance = 1e-6)
  }
})

test_that("zioprobitpostestimation: predict options (pnpar, ppar, pjoint1, pcond1, pmargin)", {
  res <- run_manual_example(
    c(
      'use "tobacco.dta", clear',
      "zioprobit tobacco education income i.female age, inflate(education income i.parent age i.female i.religion)",
      "predict double p_npar, pnpar",
      "predict double p_par, ppar",
      "predict double p_j0, pjoint1 outcome(0)",
      "predict double p_c0, pcond1 outcome(0)",
      "predict double p_m0, pmargin outcome(0)",
      "generate double err_sum = abs((p_npar + p_par) - 1)",
      "generate double err_j = abs(p_j0 - p_par * p_c0)",
      "generate double err_m = abs(p_m0 - (p_npar + p_j0))",
      "quietly summarize err_sum",
      'display "ERR_SUM=" r(max)',
      "quietly summarize err_j",
      'display "ERR_J=" r(max)',
      "quietly summarize err_m",
      'display "ERR_M=" r(max)'
    ),
    data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ERR_SUM"), 0, tolerance = 1e-10)
  expect_equal(manual_num(res, "ERR_J"), 0, tolerance = 1e-10)
  expect_equal(manual_num(res, "ERR_M"), 0, tolerance = 1e-10)
})
