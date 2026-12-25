# Stata 19 Base Reference Manual — icc
# https://www.stata.com/manuals/ricc.pdf
#
# Examples 1-3 estimate one-way and two-way ICCs, consistency of agreement,
# and mixed-effects ICCs on judges.dta:
#   list in 1/8, sepby(target)
#   icc rating target
#   icc rating target judge
#   icc rating target judge, consistency
#   icc rating target judge, mixed
#   icc rating target judge, mixed absolute
#
# Example 4 reshapes adoption.dta and estimates mixed-effects ICCs by diff:
#   by mc, sort: summarize iq*
#   reshape long iq, i(family mc) j(diff)
#   by diff, sort: icc iq family mc, mixed
#   by diff, sort: icc iq family mc, mixed absolute
#
# Example 5 tests ICCs against a nonzero test value:
#   icc rating target judge, testvalue(0.2)

test_that("icc: manual examples 1-3 judges one-way, two-way, and mixed models", {
  res <- run_manual_example(
    c(
      'use "judges.dta", clear',
      "list in 1/8, sepby(target)",
      "icc rating target",
      'display "ICC1_I=" r(icc_i)',
      'display "ICC1_AVG=" r(icc_avg)',
      'display "ICC1_NT=" r(N_target)',
      'display "ICC1_NR=" r(N_rater)',
      "icc rating target judge",
      'display "ICC2_I=" r(icc_i)',
      'display "ICC2_AVG=" r(icc_avg)',
      "icc rating target judge, consistency",
      "icc rating target judge, mixed",
      "icc rating target judge, mixed absolute"
    ),
    data = "judges"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+9\\s+1\\s+1")
  expect_manual_output_match(res, "8\\.\\s+2\\s+2\\s+4")

  expect_manual_output_match(res, "One-way random-effects model")
  expect_manual_output_match(res, "Absolute agreement")
  expect_manual_output_match(res, "Random effects: target\\s+Number of targets =\\s+6")
  expect_manual_output_match(res, "Number of raters =\\s+4")
  expect_manual_output_match(res, "Individual\\s+\\.1657418\\s+-\\s*\\.1329323\\s+\\.7225601")
  expect_manual_output_match(res, "Average\\s+\\.4427971\\s+-\\s*\\.8844422\\s+\\.9124154")
  expect_manual_output_match(res, "ICC=0\\.00: F\\(5\\.0, 18\\.0\\) = 1\\.79\\s+Prob > F = 0\\.165")

  expect_manual_output_match(res, "Two-way random-effects model")
  expect_manual_output_match(res, "Random effects: judge\\s+Number of raters =\\s+4")
  expect_manual_output_match(res, "Individual\\s+\\.2897638\\s+\\.0187865\\s+\\.7610844")
  expect_manual_output_match(res, "Average\\s+\\.6200505\\s+\\.0711368\\s+\\.927232")
  expect_manual_output_match(res, "ICC=0\\.00: F\\(5\\.0, 15\\.0\\) = 11\\.03\\s+Prob > F = 0\\.000")

  expect_manual_output_match(res, "Consistency of agreement")
  expect_manual_output_match(res, "Individual\\s+\\.7148407\\s+\\.3424648\\s+\\.9458583")
  expect_manual_output_match(res, "Average\\s+\\.9093155\\s+\\.6756747\\s+\\.9858917")

  expect_manual_output_match(res, "Two-way mixed-effects model")
  expect_manual_output_match(res, "Fixed effects: judge\\s+Number of raters =\\s+4")

  expect_equal(manual_num(res, "ICC1_I"), 0.1657418, tolerance = 5e-7)
  expect_equal(manual_num(res, "ICC1_AVG"), 0.4427971, tolerance = 5e-7)
  expect_equal(manual_num(res, "ICC1_NT"), 6)
  expect_equal(manual_num(res, "ICC1_NR"), 4)
  expect_equal(manual_num(res, "ICC2_I"), 0.2897638, tolerance = 5e-7)
  expect_equal(manual_num(res, "ICC2_AVG"), 0.6200505, tolerance = 5e-7)
})

test_that("icc: manual example 4 adoption mixed-effects ICCs by diff", {
  res <- run_manual_example(
    c(
      'use "adoption.dta", clear',
      "describe",
      "by mc, sort: summarize iq*",
      "reshape long iq, i(family mc) j(diff)",
      "by diff, sort: icc iq family mc, mixed",
      "by diff, sort: icc iq family mc, mixed absolute"
    ),
    data = "adoption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "-> mc = Mother")
  expect_manual_output_match(res, "iq3\\s+10\\s+97\\s+15\\.0037\\s+62\\s+116")
  expect_manual_output_match(res, "iq15\\s+10\\s+85\\s+15\\.0037\\s+50\\s+104")
  expect_manual_output_match(res, "-> mc = Child")
  expect_manual_output_match(res, "iq3\\s+10\\s+100\\s+15\\.0037\\s+65\\s+119")
  expect_manual_output_match(res, "Number of observations\\s+20\\s+->\\s+60")

  expect_manual_output_match(res, "-> diff = 3")
  expect_manual_output_match(res, "Random effects: family\\s+Number of targets =\\s+10")
  expect_manual_output_match(res, "Fixed effects: mc\\s+Number of raters =\\s+2")
  expect_manual_output_match(res, "Individual\\s+\\.7142152\\s+\\.1967504\\s+\\.920474")
  expect_manual_output_match(res, "Average\\s+\\.8332853\\s+\\.3288078\\s+\\.9585904")
  expect_manual_output_match(res, "F\\(9\\.0, 9\\.0\\) = 6\\.00\\s+Prob > F = 0\\.007")

  expect_manual_output_match(res, "Individual\\s+\\.7204023\\s+\\.2275148\\s+\\.9217029")
  expect_manual_output_match(res, "Average\\s+\\.8374812\\s+\\.3706917\\s+\\.9592564")
  expect_manual_output_match(res, "Individual\\s+\\.6203378\\s+\\.0293932\\s+\\.8905025")
  expect_manual_output_match(res, "Average\\s+\\.7656895\\s+\\.0571077\\s+\\.9420802")
  expect_manual_output_match(res, "Individual\\s+\\.4854727\\s+-\\s*\\.1194157\\s+\\.8466905")
  expect_manual_output_match(res, "Average\\s+\\.6536272\\s+-\\s*\\.2712191\\s+\\.9169815")
})

test_that("icc: manual example 5 testing against a nonzero value", {
  res <- run_manual_example(
    c(
      'use "judges.dta", clear',
      "icc rating target judge, testvalue(0.2)",
      'display "TV=" r(testvalue)'
    ),
    data = "judges"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Individual\\s+\\.2897638\\s+\\.0187865\\s+\\.7610844")
  expect_manual_output_match(res, "Average\\s+\\.6200505\\s+\\.0711368\\s+\\.927232")
  expect_manual_output_match(res, "ICC\\(1\\)=0\\.20: F\\(5\\.0, 5\\.3\\) = 1\\.54\\s+Prob > F = 0\\.317")
  expect_manual_output_match(res, "ICC\\(k\\)=0\\.20: F\\(5\\.0, 9\\.4\\) = 4\\.35\\s+Prob > F = 0\\.026")
  expect_equal(manual_num(res, "TV"), 0.2, tolerance = 1e-12)
})

test_that("icc: R oracle reproduces one-way and two-way ICC estimators", {
  j <- as.data.frame(haven::read_dta(manual_data_path("judges")))
  expect_equal(dim(j), c(24, 3))
  n <- length(unique(j$target))
  k <- length(unique(j$judge))
  expect_equal(c(n, k), c(6, 4))
  Y <- matrix(j$rating, nrow = n, ncol = k, byrow = TRUE)
  grand <- mean(Y)
  rowm <- rowMeans(Y)
  colm <- colMeans(Y)
  SSR <- k * sum((rowm - grand)^2)
  SSC <- n * sum((colm - grand)^2)
  SST <- sum((Y - grand)^2)
  SSE <- SST - SSR - SSC
  BMS <- SSR / (n - 1)
  JMS <- SSC / (k - 1)
  EMS <- SSE / ((n - 1) * (k - 1))
  WMS <- (SST - SSR) / (n * (k - 1))

  icc1_i <- (BMS - WMS) / (BMS + (k - 1) * WMS)
  icc1_avg <- (BMS - WMS) / BMS
  iccA1 <- (BMS - EMS) / (BMS + (k - 1) * EMS + (k / n) * (JMS - EMS))
  iccAk <- (BMS - EMS) / (BMS + (1 / n) * (JMS - EMS))
  iccC1 <- (BMS - EMS) / (BMS + (k - 1) * EMS)
  iccCk <- (BMS - EMS) / BMS

  expect_equal(c(icc1_i, icc1_avg), c(0.1657418, 0.4427971), tolerance = 5e-7)
  expect_equal(c(iccA1, iccAk), c(0.2897638, 0.6200505), tolerance = 5e-7)
  expect_equal(c(iccC1, iccCk), c(0.7148407, 0.9093155), tolerance = 5e-7)

  ad <- as.data.frame(haven::read_dta(manual_data_path("adoption")))
  expect_equal(dim(ad), c(20, 5))
  expect_equal(sum(haven::as_factor(ad$mc) == "Mother"), 10)
  expect_equal(sum(haven::as_factor(ad$mc) == "Child"), 10)
})
