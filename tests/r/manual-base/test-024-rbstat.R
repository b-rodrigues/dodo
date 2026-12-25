# Stata 19 Base Reference Manual — bstat
# https://www.stata.com/manuals/rbstat.pdf
#
# The worked example creates a residual-resampling bootstrap dataset from auto
# data and reports it with bstat:
#   use auto
#   regress mpg weight length
#   matrix b = e(b); local n = e(N); predict res, residuals
#   set seed 54321
#   generate rid = int(_N*runiform())+1
#   matrix score double y = b
#   replace y = y + res[rid]
#   regress y weight length
#   program mysim_r ... end
#   set seed 54321
#   mysim_r b, res(res)
#   set seed 54321
#   simulate, reps(200) nodots: mysim_r b, res(res)
#   bstat, stat(b) n(`n')
#
# Manual initial OLS (mpg on weight length):
#   N 74, F(2, 71) 69.34, Model 1616.08062 (df 2), Residual 827.378835 (df 71),
#   Total 2443.45946 (df 73), R2 .6614, Adj R2 .6519, RMSE 3.4137
#   weight -.0038515 (.001586), length -.0795935 (.0553577),
#   _cons 47.88487 (6.08787)
# Manual seeded resampled regression (seed 54321):
#   F(2, 71) 100.11, Model 1695.70314, Residual 601.341031,
#   Total 2297.04417, R2 .7382, Adj R2 .7308, RMSE 2.9103
#   weight -.0029676 (.0013521), length -.1158425 (.047194),
#   _cons 51.72451 (5.190075)
# Manual bstat output:
#   N 74, Replications 200
#   _b_weight -.0038515 .0014673 z -2.62 P>|z| .009 CI [-.0067274, -.0009756]
#   _b_length -.0795935 .0509772 z -1.56 P>|z| .118 CI [-.1795069, .0203199]
#   _b_cons   47.88487  5.650947  z 8.47 P>|z| .000 CI [36.80922, 58.96053]

test_that("bstat: manual residual-resampling bootstrap example and bstat report", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "regress mpg weight length",
      "matrix b = e(b)",
      "local n = e(N)",
      "predict res, residuals",
      "set seed 54321",
      "generate rid = int(_N*runiform())+1",
      "matrix score double y = b",
      "replace y = y + res[rid]",
      "regress y weight length",
      "program mysim_r",
      "version 19",
      "syntax name(name=bvector), res(varname)",
      "tempvar y rid",
      "local xvars : colnames `bvector'",
      "local cons _cons",
      "local xvars : list xvars - cons",
      "matrix score double `y' = `bvector'",
      "generate long `rid' = int(_N*runiform()) + 1",
      "replace `y' = `y' + `res'[`rid']",
      "regress `y' `xvars'",
      "end",
      "set seed 54321",
      "mysim_r b, res(res)",
      "set seed 54321",
      "simulate, reps(200) nodots: mysim_r b, res(res)",
      "bstat, stat(b) n(`n')"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Initial OLS from the manual example.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*69\\.34")
  expect_manual_output_match(res, "Model\\s+1616\\.08062\\s+2\\s+808\\.040312")
  expect_manual_output_match(res, "Residual\\s+827\\.378835\\s+71\\s+11\\.653223")
  expect_manual_output_match(res, "Total\\s+2443\\.45946\\s+73\\s+33\\.4720474")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6614")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6519")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.4137")
  expect_manual_output_match(res, "weight\\s+-\\.0038515\\s+\\.001586\\s+-2\\.43\\s+0\\.018")
  expect_manual_output_match(res, "length\\s+-\\.0795935\\s+\\.0553577\\s+-1\\.44\\s+0\\.155")
  expect_manual_output_match(res, "_cons\\s+47\\.88487\\s+6\\.08787\\s+7\\.87\\s+0\\.000")

  # Seeded resampled regression.
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*100\\.11")
  expect_manual_output_match(res, "Model\\s+1695\\.70314\\s+2\\s+847\\.851568")
  expect_manual_output_match(res, "Residual\\s+601\\.341031\\s+71\\s+8\\.46959199")
  expect_manual_output_match(res, "Total\\s+2297\\.04417\\s+73\\s+31\\.4663585")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7382")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.7308")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*2\\.9103")
  expect_manual_output_match(res, "weight\\s+-\\.0029676\\s+\\.0013521\\s+-2\\.19\\s+0\\.031")
  expect_manual_output_match(res, "length\\s+-\\.1158425\\s+\\.047194\\s+-2\\.45\\s+0\\.017")
  expect_manual_output_match(res, "_cons\\s+51\\.72451\\s+5\\.190075\\s+9\\.97\\s+0\\.000")

  # bstat report.
  expect_manual_output_match(res, "Bootstrap results")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*200")
  expect_manual_output_match(
    res,
    "_b_weight\\s+-\\.0038515\\s+\\.0014673\\s+-2\\.62\\s+0\\.009\\s+-\\.0067274\\s+-\\.0009756"
  )
  expect_manual_output_match(
    res,
    "_b_length\\s+-\\.0795935\\s+\\.0509772\\s+-1\\.56\\s+0\\.118\\s+-\\.1795069\\s+\\.0203199"
  )
  # Exact 47.88487 + 1.959964 * 5.650947 = 58.960523 (1e-5 last-digit rounding).
  expect_manual_output_match(
    res,
    "_b_cons\\s+47\\.88487\\s+5\\.650947\\s+8\\.47\\s+0\\.000\\s+36\\.80922\\s+58\\.9605[23]"
  )
})

test_that("bstat: R oracle verifies the initial regression and observed coefficients", {
  d <- manual_auto_df()
  fit <- lm(mpg ~ weight + length, data = d)
  s <- summary(fit)
  b <- coef(fit)

  expect_equal(nobs(fit), 74)
  expect_equal(b[["weight"]], -0.0038515, tolerance = 1e-6)
  expect_equal(b[["length"]], -0.0795935, tolerance = 1e-6)
  expect_equal(b[["(Intercept)"]], 47.88487, tolerance = 1e-5)
  expect_equal(s$r.squared, 0.6614, tolerance = 1e-4)
  expect_equal(s$adj.r.squared, 0.6519, tolerance = 1e-4)
  expect_equal(s$sigma, 3.4137, tolerance = 1e-4)
  expect_equal(s$fstatistic[["value"]], 69.34, tolerance = 5e-3)
  expect_equal(sum(s$residuals^2), 827.378835, tolerance = 1e-3)

  # bstat reports the observed coefficients from this regression; the seeded
  # resampling distribution and bootstrap SEs depend on Stata's RNG and are
  # compared against the manual's printed values in the example test above.
  expect_equal(b[["weight"]], -0.0038515, tolerance = 1e-6)
  expect_equal(b[["length"]], -0.0795935, tolerance = 1e-6)
  expect_equal(b[["(Intercept)"]], 47.88487, tolerance = 1e-5)
})
