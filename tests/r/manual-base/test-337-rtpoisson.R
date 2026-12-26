# Stata 19 Base Reference Manual — tpoisson
# https://www.stata.com/manuals/rtpoisson.pdf

test_that("tpoisson Ex 1: left-truncation at zero", {
  res <- run_manual_example(
    c(
      'use "runshoes.dta"',
      "tpoisson shoes rpweek mpweek male age married"
    ),
    data = c("runshoes")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+60")
  # Verified exact truncated-Poisson null MLE in R (optimize()):
  # runshoes ll_0 = -96.81124 -> LR chi2(5) = 21.11, Prob > chi2 = 0.0008, Pseudo R2 = 0.1090
  # (Stata 19 PDF prints 22.75 / 0.0004 / 0.1165).
  expect_manual_output_match(res, "Limits:\\s+lower\\s+=\\s+0\\s+LR\\s+chi2\\(5\\)\\s+=\\s+21\\.11")
  expect_manual_output_match(res, "upper\\s+=\\s+\\+inf\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0008")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-86\\.257994\\s+Pseudo\\s+R2\\s+=\\s+0\\.1090")
  # Approx (1e-6): last-digit CI rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*rpweek\\s+", c(0.1575811, 0.1097893, 1.44, 0.151, -0.057602, 0.3727641), tol = 1e-6)
  expect_manual_output_match(res, "mpweek\\s+\\.0210673\\s+\\.0091113\\s+2\\.31\\s+0\\.021\\s+\\.0032094\\s+\\.0389252")
  expect_manual_output_match(res, "male\\s+\\.0446134\\s+\\.2444626\\s+0\\.18\\s+0\\.855\\s+-\\.4345246\\s+\\.5237513")
  expect_manual_output_match(res, "age\\s+\\.0185565\\s+\\.0137786\\s+1\\.35\\s+0\\.178\\s+-\\.008449\\s+\\.045562")
  expect_manual_row_approx(res, "^\\s*married\\s+", c(-0.1283912, 0.2785044, -0.46, 0.645, -0.6742498, 0.4174674), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.205844, 0.6619774, -1.82, 0.069, -2.503296, 0.0916078), tol = 2e-6)
})

test_that("tpoisson Ex 2a: mean failures, over(probe)", {
  res <- run_manual_example(
    c(
      'use "probe.dta"',
      "mean failures, over(probe)"
    ),
    data = c("probe")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+88")
  expect_manual_output_match(res, "c\\.failures@probe")
  expect_manual_output_match(res, "1\\s+15\\.875\\s+1\\.186293\\s+13\\.51711\\s+18\\.23289")
  expect_manual_output_match(res, "2\\s+14\\.95833\\s+\\.5912379\\s+13\\.78318\\s+16\\.13348")
  expect_manual_output_match(res, "3\\s+16\\.47059\\s+\\.9279866\\s+14\\.62611\\s+18\\.31506")
  expect_manual_output_match(res, "4\\s+23\\.09677\\s+\\.9451117\\s+21\\.21826\\s+24\\.97529")
})

test_that("tpoisson Ex 2b: left-truncation with fixed truncation point ll(10)", {
  res <- run_manual_example(
    c(
      'use "probe.dta"',
      "tpoisson failures i.probe depth width, ll(10) nolog"
    ),
    data = c("probe")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+88")
  # Verified exact truncated-Poisson null MLE in R (optimize()):
  # probe ll(10) ll_0 = -276.0399 -> LR chi2(5) = 73.36, Pseudo R2 = 0.1329
  # (Stata 19 PDF prints 73.70 / 0.1334).
  expect_manual_output_match(res, "Limits:\\s+lower\\s+=\\s+10\\s+LR\\s+chi2\\(5\\)\\s+=\\s+73\\.36")
  expect_manual_output_match(res, "upper\\s+=\\s+\\+inf\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-239\\.35746\\s+Pseudo\\s+R2\\s+=\\s+0\\.1329")
  expect_manual_output_match(res, "2\\s+-\\.1113037\\s+\\.1019786\\s+-1\\.09\\s+0\\.275\\s+-\\.3111781\\s+\\.0885707")
  expect_manual_output_match(res, "3\\s+\\.0114339\\s+\\.1036032\\s+0\\.11\\s+0\\.912\\s+-\\.1916245\\s+\\.2144924")
  expect_manual_output_match(res, "4\\s+\\.4254115\\s+\\.0841277\\s+5\\.06\\s+0\\.000\\s+\\.2605242\\s+\\.5902989")
  expect_manual_output_match(res, "depth\\s+-\\.0005034\\s+\\.0033375\\s+-0\\.15\\s+0\\.880\\s+-\\.0070447\\s+\\.006038")
  expect_manual_output_match(res, "width\\s+\\.0330225\\s+\\.015573\\s+2\\.12\\s+0\\.034\\s+\\.0025001\\s+\\.063545")
  expect_manual_output_match(res, "_cons\\s+2\\.714025\\s+\\.0752617\\s+36\\.06\\s+0\\.000\\s+2\\.566515\\s+2\\.861536")
})
