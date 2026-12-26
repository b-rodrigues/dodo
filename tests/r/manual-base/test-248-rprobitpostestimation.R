# Stata 19 Base Reference Manual — probitpostestimation
# https://www.stata.com/manuals/rprobitpostestimation.pdf
#
# Remarks (Obtaining predicted values):
#   predict pred
#   predict stdp, stdp
#   generate hat = stdp^2*pred*(1-pred)
#
# Example 1:
#   predict p
#   summarize foreign p
#   predict p2, rules
#   summarize foreign p p2
#   predict p3, asif
#   summarize for p p2 p3

test_that("probitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "repair.dta", clear',
      "probit foreign b3.repair",
      "predict p",
      "summarize foreign p",
      "predict p2, rules",
      "summarize foreign p p2",
      "predict p3, asif",
      "summarize for p p2 p3"
    ),
    data = "repair"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(foreign\\)\\)")
  expect_manual_output_match(res, "\\(10 missing values generated\\)")
  expect_manual_output_match(res, "foreign\\s+58\\s+\\.2068966\\s+\\.4086186\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+48\\s+\\.25\\s+\\.1956984\\s+\\.1\\s+\\.5")
  expect_manual_output_match(res, "p2\\s+58\\s+\\.2068966\\s+\\.2016268\\s+0\\s+\\.5")
  expect_manual_output_match(res, "p3\\s+58\\s+\\.2931034\\s+\\.2016268\\s+\\.1\\s+\\.5")
})

test_that("probitpostestimation: manual pred, stdp, and hat leverage example", {
  res <- run_manual_example(
    c(
      'use "repair.dta", clear',
      "probit foreign b3.repair",
      "predict pred",
      "predict stdp, stdp",
      "generate hat = stdp^2*pred*(1-pred)",
      "summarize pred stdp hat if e(sample)",
      'save "repair_hat.dta", replace'
    ),
    data = "repair"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(foreign\\)\\)")
  expect_manual_output_match(res, "\\(10 missing values generated\\)")

  # The manual shows these three commands without printing their tables;
  # reference summaries come from R glm(..., binomial("probit")) on repair.dta
  # excluding the 10 perfectly-predicted repair == 1 observations.
  expect_manual_row_approx(res, "^\\s*pred\\b", c(48, 0.25, 0.1956984, 0.1, 0.5), tol = 1e-6, label = "pred")
  # 3.3e-6 / 5.3e-6 IRLS stopping diff vs R glm() on repair.dta
  expect_manual_row_approx(res, "^\\s*stdp\\b", c(48, 0.3058348, 0.0081613, 0.2954090, 0.3120903), tol = 1e-5, label = "stdp")
  expect_manual_row_approx(res, "^\\s*hat\\b", c(48, 0.0136600, 0.0063849, 0.0087660, 0.0218166), tol = 1e-6, label = "hat")

  df <- haven::read_dta(file.path(res$workdir, "repair_hat.dta"))
  expect_equal(nrow(df), 58L)
  r1 <- as.numeric(df$repair) == 1
  r2 <- as.numeric(df$repair) == 2
  r3 <- as.numeric(df$repair) == 3
  expect_equal(sum(r1), 10L)
  expect_equal(sum(r2), 30L)
  expect_equal(sum(r3), 18L)

  expect_true(all(is.na(df$pred[r1])))
  expect_true(all(is.na(df$hat[r1])))

  expect_equal(as.numeric(df$pred[r2]), rep(0.1, 30L), tolerance = 1e-6)
  expect_equal(as.numeric(df$pred[r3]), rep(0.5, 18L), tolerance = 1e-6)
  expect_equal(as.numeric(df$stdp[r2]), rep(0.3120903, 30L), tolerance = 1e-5)
  expect_equal(as.numeric(df$stdp[r3]), rep(0.2954090, 18L), tolerance = 1e-6)
  expect_equal(as.numeric(df$hat[r2]), rep(0.00876603, 30L), tolerance = 1e-6)
  expect_equal(as.numeric(df$hat[r3]), rep(0.02181662, 18L), tolerance = 1e-6)

  in_samp <- !r1
  expect_equal(
    as.numeric(df$hat[in_samp]),
    as.numeric(df$stdp[in_samp])^2 * as.numeric(df$pred[in_samp]) * (1 - as.numeric(df$pred[in_samp])),
    tolerance = 1e-8 # Stata generate defaults to 32-bit float storage
  )
})

