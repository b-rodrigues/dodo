# Stata 19 Base Reference Manual — ivpoisson
# https://www.stata.com/manuals/rivpoisson.pdf
#
# Example 1 fits the additive-error GMM exponential mean model on website.dta:
#   ivpoisson gmm visits ad female (time = phone frfam)
#
# Example 2 fits the multiplicative-error model on trip.dta, then replays IRRs:
#   ivpoisson gmm trips cbd ptn worker weekend (tcost = pt), multiplicative
#   ivpoisson, irr
#
# Example 3 fits the control-function estimator on trip.dta:
#   ivpoisson cfunction trips cbd ptn worker weekend (tcost = pt)

test_that("ivpoisson: manual example 1 GMM with additive errors", {
  res <- run_manual_example(
    c(
      'use "website.dta", clear',
      "ivpoisson gmm visits ad female (time = phone frfam)",
      'display "E_N=" e(N)',
      'display "E_Q=" e(Q)'
    ),
    data = "website"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exponential mean model with endogenous regressors")
  expect_manual_output_match(res, "Number of parameters =\\s+4\\s+Number of obs\\s+=\\s+500")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+5")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")

  expect_manual_output_match(res, "time\\s+\\.0589294\\s+\\.0107942\\s+5\\.46\\s+0\\.000\\s+\\.0377732\\s+\\.0800857")
  expect_manual_output_match(res, "ad\\s+\\.137344\\s+\\.010157\\s+13\\.52\\s+0\\.000\\s+\\.1174366\\s+\\.1572515")
  expect_manual_output_match(res, "female\\s+-\\s*\\.0247707\\s+\\.0376218\\s+-0\\.66\\s+0\\.510\\s+-\\s*\\.098508\\s+\\.0489666")
  expect_manual_output_match(res, "_cons\\s+1\\.041505\\s+\\.0385848\\s+26\\.99\\s+0\\.000\\s+\\.9658807\\s+1\\.11713")
  expect_manual_output_match(res, "Endogenous: time")
  expect_manual_output_match(res, "Exogenous: ad female phone frfam")

  expect_equal(manual_num(res, "E_N"), 500)
  expect_equal(manual_num(res, "E_Q"), 0.00025811, tolerance = 5e-8)
})

test_that("ivpoisson: manual examples 2-3 multiplicative GMM, IRR replay, and control function", {
  res <- run_manual_example(
    c(
      'use "trip.dta", clear',
      "ivpoisson gmm trips cbd ptn worker weekend (tcost = pt), multiplicative",
      "ivpoisson, irr",
      "ivpoisson cfunction trips cbd ptn worker weekend (tcost = pt)",
      'display "E_N=" e(N)'
    ),
    data = "trip"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 2: multiplicative GMM.
  expect_manual_output_match(res, "note: model is exactly identified\\.")
  expect_manual_output_match(res, "Number of parameters =\\s+6\\s+Number of obs\\s+=\\s+5,000")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+6")
  expect_manual_output_match(res, "tcost\\s+\\.0352185\\s+\\.0098182\\s+3\\.59\\s+0\\.000\\s+\\.0159752\\s+\\.0544617")
  expect_manual_output_match(res, "cbd\\s+-\\s*\\.008398\\s+\\.0020172\\s+-4\\.16\\s+0\\.000\\s+-\\s*\\.0123517\\s+-\\s*\\.0044444")
  expect_manual_output_match(res, "ptn\\s+-\\s*\\.0113146\\s+\\.0021819\\s+-5\\.19\\s+0\\.000\\s+-\\s*\\.015591\\s+-\\s*\\.0070383")
  expect_manual_output_match(res, "worker\\s+\\.6623018\\s+\\.0519909\\s+12\\.74\\s+0\\.000\\s+\\.5604015\\s+\\.764202")
  expect_manual_output_match(res, "weekend\\s+\\.3009323\\s+\\.0362682\\s+8\\.30\\s+0\\.000\\s+\\.2298479\\s+\\.3720167")
  expect_manual_output_match(res, "_cons\\s+\\.2654423\\s+\\.1550127\\s+1\\.71\\s+0\\.087\\s+-\\s*\\.0383769\\s+\\.5692616")

  # IRR replay.
  expect_manual_output_match(res, "trips\\s+IRR")
  expect_manual_output_match(res, "tcost\\s+1\\.035846\\s+\\.0101701\\s+3\\.59\\s+0\\.000\\s+1\\.016103\\s+1\\.055972")
  expect_manual_output_match(res, "worker\\s+1\\.939251\\s+\\.1008234\\s+12\\.74\\s+0\\.000\\s+1\\.751376\\s+2\\.14728")
  expect_manual_output_match(res, "_cons\\s+1\\.304008\\s+\\.2021377\\s+1\\.71\\s+0\\.087\\s+\\.9623501\\s+1\\.766962")
  expect_manual_output_match(res, "Note: _cons estimates baseline incidence rate\\.")

  # Example 3: control-function estimator.
  expect_manual_output_match(res, "Number of parameters =\\s+13\\s+Number of obs\\s+=\\s+5,000")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+13")
  expect_manual_output_match(res, "cbd\\s+-\\s*\\.0082567\\s+\\.0020005\\s+-4\\.13\\s+0\\.000\\s+-\\s*\\.0121777\\s+-\\s*\\.0043357")
  expect_manual_output_match(res, "ptn\\s+-\\s*\\.0113719\\s+\\.0021625\\s+-5\\.26\\s+0\\.000\\s+-\\s*\\.0156102\\s+-\\s*\\.0071335")
  expect_manual_output_match(res, "worker\\s+\\.6903044\\s+\\.0521642\\s+13\\.23\\s+0\\.000\\s+\\.5880645\\s+\\.7925444")
  expect_manual_output_match(res, "weekend\\s+\\.2978149\\s+\\.0356474\\s+8\\.35\\s+0\\.000\\s+\\.2279472\\s+\\.3676825")
  expect_manual_output_match(res, "tcost\\s+\\.0320718\\s+\\.0092738\\s+3\\.46\\s+0\\.001\\s+\\.0138955\\s+\\.0502481")
  expect_manual_output_match(res, "pt\\s+\\.7739176\\s+\\.0150072\\s+51\\.57\\s+0\\.000\\s+\\.7445041\\s+\\.8033312")
  expect_manual_output_match(res, "/c_tcost\\s+\\.1599984\\s+\\.0111752\\s+14\\.32\\s+0\\.000\\s+\\.1380954\\s+\\.1819014")

  expect_equal(manual_num(res, "E_N"), 5000)
})

test_that("ivpoisson: R oracle validates website and trip samples", {
  w <- as.data.frame(haven::read_dta(manual_data_path("website")))
  expect_equal(dim(w), c(500, 6))
  expect_equal(mean(w$visits), 5.028, tolerance = 5e-7)
  expect_equal(mean(w$time), 3.1927, tolerance = 5e-7)
  expect_equal(mean(w$female), 0.486, tolerance = 5e-7)

  t <- as.data.frame(haven::read_dta(manual_data_path("trip")))
  expect_equal(dim(t), c(5000, 7))
  expect_equal(mean(t$trips), 3.7692, tolerance = 5e-7)
  expect_equal(mean(t$worker), 0.8448, tolerance = 5e-7)
  expect_equal(mean(t$weekend), 0.2784, tolerance = 5e-7)
  expect_true(all(c("trips", "cbd", "ptn", "worker", "weekend", "tcost", "pt") %in% names(t)))
})
