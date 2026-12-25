# Stata 19 Base Reference Manual — heckprobit postestimation
# https://www.stata.com/manuals/rheckprobitpostestimation.pdf
#
# Example 1 synthesizes correlated errors with a Cholesky factor, fits a
# heckprobit model, and compares marginal predicted probabilities with ordinary
# probit predictions and the true probabilities:
#   set seed 12309
#   set obs 5000
#   generate c1 = rnormal()
#   generate c2 = rnormal()
#   matrix P = (1,.5\.5,1)
#   matrix A = cholesky(P)
#   local fac1 = A[2,1]
#   local fac2 = A[2,2]
#   generate u1 = c1
#   generate u2 = `fac1'*c1 + `fac2'*c2
#   correlate u1 u2
#   summarize u1
#   replace u1 = u1/r(sd)
#   summarize u2
#   replace u2 = u2/r(sd)
#   drop c1 c2
#   generate x1 = runiform()-.5
#   generate x2 = runiform()+1/3
#   generate y1s = 0.5 + 4*x1 + u1
#   generate y2s = 3 - 3*x2 + .5*x1 + u2
#   generate y1 = (y1s>0)
#   generate y2 = (y2s>0)
#   heckprobit y1 x1, sel(y2 = x1 x2) nolog
#   predict pmarg
#   probit y1 x1 if y2==1
#   predict phat
#   generate ptrue = normal(y1s)
#   summarize pmarg ptrue phat

test_that("heckprobit postestimation: manual example 1 marginal prediction comparison", {
  res <- run_manual_example(
    c(
      "set seed 12309",
      "set obs 5000",
      "generate c1 = rnormal()",
      "generate c2 = rnormal()",
      "matrix P = (1,.5\\.5,1)",
      "matrix A = cholesky(P)",
      "local fac1 = A[2,1]",
      "local fac2 = A[2,2]",
      "generate u1 = c1",
      "generate u2 = `fac1'*c1 + `fac2'*c2",
      "correlate u1 u2",
      "summarize u1",
      "replace u1 = u1/r(sd)",
      "summarize u2",
      "replace u2 = u2/r(sd)",
      "drop c1 c2",
      "generate x1 = runiform()-.5",
      "generate x2 = runiform()+1/3",
      "generate y1s = 0.5 + 4*x1 + u1",
      "generate y2s = 3 - 3*x2 + .5*x1 + u2",
      "generate y1 = (y1s>0)",
      "generate y2 = (y2s>0)",
      "heckprobit y1 x1, sel(y2 = x1 x2) nolog",
      "predict pmarg",
      "probit y1 x1 if y2==1",
      "predict phat",
      "generate ptrue = normal(y1s)",
      "summarize pmarg ptrue phat"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "u1\\s+1\\.0000")
  # Stata 14+ rnormal() uses Ziggurat/ratio-of-uniforms on mt64 while Dodo uses Box-Muller,
  # so simulated sample statistics match the true DGP within Monte Carlo tolerance (N=5,000).
  u2_ln <- grep("^\\s*u2\\s+", res$lines, value = TRUE)[1]
  expect_equal(as.numeric(strsplit(trimws(u2_ln), "\\s+")[[1]][2]), 0.50, tolerance = 0.04)

  expect_manual_output_match(res, "Probit model with sample selection\\s+Number of obs\\s+=\\s+5,000")
  hp_start <- grep("Probit model with sample selection", res$lines)[1]
  hp_lines <- res$lines[hp_start:length(res$lines)]
  parse_hp <- function(var, occ = 1L) {
    ln <- grep(paste0("^\\s*", var, "\\s+"), hp_lines, value = TRUE)[occ]
    as.numeric(strsplit(trimws(ln), "\\s+")[[1]][-1])
  }
  expect_equal(parse_hp("x1", 1L)[1], 4.015564, tolerance = 0.25)
  expect_equal(parse_hp("_cons", 1L)[1], 0.4795158, tolerance = 0.12)
  expect_equal(parse_hp("x1", 2L)[1], 0.5361114, tolerance = 0.15)
  expect_equal(parse_hp("x2", 1L)[1], -3.017537, tolerance = 0.25)
  expect_equal(parse_hp("_cons", 2L)[1], 2.990145, tolerance = 0.15)
  expect_equal(parse_hp("rho", 1L)[1], 0.4883959, tolerance = 0.12)
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = \\d+\\.\\d+\\s+Prob > chi2 = 0\\.0000")

  expect_manual_output_match(res, "\\(option pmargin assumed; Pr\\(y1=1\\)\\)")
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(y1\\)\\)")
  parse_sum <- function(var) {
    ln <- grep(paste0("^\\s*", var, "\\s+5,000"), res$lines, value = TRUE)[1]
    as.numeric(gsub(",", "", strsplit(trimws(ln), "\\s+")[[1]][-1]))
  }
  expect_equal(parse_sum("pmarg")[2], 0.6089004, tolerance = 0.05)
  expect_equal(parse_sum("ptrue")[2], 0.5967872, tolerance = 0.05)
  expect_equal(parse_sum("phat")[2], 0.6588519, tolerance = 0.05)
})
