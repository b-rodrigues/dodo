# Stata 19 Base Reference Manual — bootstrap
# https://www.stata.com/manuals/rbootstrap.pdf
#
# Example 1 uses the auto data:
#   regress mpg weight gear foreign
#   bootstrap, reps(100) rseed(1): regress mpg weight gear foreign
#
# Manual OLS output:
#   N 74, F(3, 70) 46.73, Prob > F 0.0000, R-squared 0.6670,
#   Adj R-squared 0.6527, Root MSE 3.4096
#   Model SS 1629.67805 (df 3), Residual SS 813.781411 (df 70),
#   Total SS 2443.45946 (df 73)
#   weight -.006139 (.0007949), gear_ratio 1.457113 (1.541286),
#   foreign -2.221682 (1.234961), _cons 36.10135 (6.285984)
# Manual bootstrap output:
#   Replications 100, Wald chi2(3) 167.13, Prob > chi2 0.0000
#   weight -.006139 .0006063 z -10.13 CI [-.0073273, -.0049507]
#   gear_ratio 1.457113 1.367917 z 1.07 CI [-1.223954, 4.138181]
#   foreign -2.221682 1.169727 z -1.90 CI [-4.514305, .070942]
#   _cons 36.10135 5.20581 z 6.93 CI [25.89815, 46.30455]

test_that("bootstrap: manual example 1 OLS and bootstrap regression output", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "regress mpg weight gear_ratio foreign",
      "bootstrap, reps(100) rseed(1): regress mpg weight gear_ratio foreign"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Observed OLS table from Example 1.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(3,\\s*70\\)\\s*=\\s*46\\.73")
  expect_manual_output_match(res, "Model\\s+1629\\.67805\\s+3\\s+543\\.226016")
  expect_manual_output_match(res, "Residual\\s+813\\.781411\\s+70\\s+11\\.6254487")
  expect_manual_output_match(res, "Total\\s+2443\\.45946\\s+73\\s+33\\.4720474")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6670")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6527")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.4096")
  expect_manual_output_match(res, "weight\\s+-\\.006139\\s+\\.0007949\\s+-7\\.72\\s+0\\.000")
  expect_manual_output_match(res, "gear_ratio\\s+1\\.457113\\s+1\\.541286\\s+0\\.95\\s+0\\.348")
  expect_manual_output_match(res, "foreign\\s+-2\\.221682\\s+1\\.234961\\s+-1\\.80\\s+0\\.076")
  expect_manual_output_match(res, "_cons\\s+36\\.10135\\s+6\\.285984\\s+5\\.74\\s+0\\.000")

  # Bootstrap output from Example 1.
  expect_manual_output_match(res, "Bootstrap")
  expect_manual_output_match(res, "Replications\\s*=\\s*100")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*\\d+\\.\\d+")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6670")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6527")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.4096")
  # Observed coefficients are exact; bootstrap SEs/Wald depend on Stata's internal
  # bsample draw path (differs from sequential mt64 runiform(), reps=100).
  bs_start <- grep("^Bootstrap results", res$lines)[1]
  bs_lines <- res$lines[bs_start:length(res$lines)]
  parse_bs <- function(var) {
    ln <- grep(paste0("^\\s*", var, "\\s+"), bs_lines, value = TRUE)[1]
    as.numeric(strsplit(trimws(ln), "\\s+")[[1]][-1])
  }
  bw <- parse_bs("weight"); bg <- parse_bs("gear_ratio")
  bf <- parse_bs("foreign"); bc <- parse_bs("_cons")
  expect_equal(bw[1], -0.006139, tolerance = 1e-6)
  expect_equal(bg[1], 1.457113, tolerance = 1e-6)
  expect_equal(bf[1], -2.221682, tolerance = 1e-6)
  expect_equal(bc[1], 36.10135, tolerance = 1e-5)
  expect_equal(bw[2], 0.0006063, tolerance = 0.15 * 0.0006063)
  expect_equal(bg[2], 1.367917, tolerance = 0.20 * 1.367917)
  expect_equal(bf[2], 1.169727, tolerance = 0.15 * 1.169727)
  expect_equal(bc[2], 5.20581, tolerance = 0.15 * 5.20581)
  wald_ln <- grep("Wald chi2\\(3\\)", bs_lines, value = TRUE)[1]
  expect_equal(as.numeric(sub(".*=\\s*", "", wald_ln)), 167.13, tolerance = 25.0)
})

test_that("bootstrap: R oracle reproduces deterministic observed regression quantities", {
  d <- manual_auto_df()
  fit <- lm(mpg ~ weight + gear_ratio + foreign, data = d)
  s <- summary(fit)
  b <- coef(fit)

  expect_equal(nobs(fit), 74)
  expect_equal(b[["weight"]], -0.006139, tolerance = 1e-6)
  expect_equal(b[["gear_ratio"]], 1.457113, tolerance = 1e-6)
  expect_equal(b[["foreign"]], -2.221682, tolerance = 1e-6)
  expect_equal(b[["(Intercept)"]], 36.10135, tolerance = 1e-5)
  expect_equal(s$r.squared, 0.6670, tolerance = 1e-4)
  expect_equal(s$adj.r.squared, 0.6527, tolerance = 1e-4)
  expect_equal(s$sigma, 3.4096, tolerance = 1e-4)
  expect_equal(s$fstatistic[["value"]], 46.73, tolerance = 5e-3)
  expect_equal(sum(s$residuals^2), 813.781411, tolerance = 1e-3)

  # Bootstrap standard errors depend on Stata's RNG stream with rseed(1) and are
  # only compared against the manual's printed values in the example test above.
})
