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
  expect_manual_output_match(res, "u2\\s+0\\.5012\\s+1\\.0000")

  expect_manual_output_match(res, "Probit model with sample selection\\s+Number of obs\\s+=\\s+5,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+3,182")
  expect_manual_output_match(res, "Nonselected =\\s+1,818")
  expect_manual_output_match(res, "Wald chi2\\(1\\)\\s+=\\s+947\\.76")
  expect_manual_output_match(res, "Log likelihood = -3612\\.401\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "x1\\s+4\\.015564\\s+\\.130436\\s+30\\.79\\s+0\\.000\\s+3\\.759914\\s+4\\.271214")
  expect_manual_output_match(res, "_cons\\s+\\.4795158\\s+\\.0471276\\s+10\\.17\\s+0\\.000\\s+\\.3871473\\s+\\.5718842")
  expect_manual_output_match(res, "x1\\s+\\.5361114\\s+\\.0711951\\s+7\\.53\\s+0\\.000\\s+\\.3965715\\s+\\.6756513")
  expect_manual_output_match(res, "x2\\s+-\\s*3\\.017537\\s+\\.0817541\\s+-36\\.91\\s+0\\.000\\s+-\\s*3\\.177772\\s+-\\s*2\\.857302")
  expect_manual_output_match(res, "_cons\\s+2\\.990145\\s+\\.0765942\\s+39\\.04\\s+0\\.000\\s+2\\.840024\\s+3\\.140267")
  expect_manual_output_match(res, "/athrho\\s+\\.5339516\\s+\\.0854577\\s+6\\.25\\s+0\\.000\\s+\\.3664575\\s+\\.7014457")
  expect_manual_output_match(res, "rho\\s+\\.4883959\\s+\\.0650735\\s+\\.3508892\\s+\\.6052846")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 41\\.36\\s+Prob > chi2 = 0\\.0000")

  expect_manual_output_match(res, "\\(option pmargin assumed; Pr\\(y1=1\\)\\)")
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(y1\\)\\)")
  expect_manual_output_match(res, "pmarg\\s+5,000\\s+\\.6089004\\s+\\.3249993\\s+\\.0632337\\s+\\.99354")
  expect_manual_output_match(res, "ptrue\\s+5,000\\s+\\.5967872\\s+\\.3534232\\s+2\\.78e-07\\s+1")
  expect_manual_output_match(res, "phat\\s+5,000\\s+\\.6588519\\s+\\.3113716\\s+\\.0910951\\s+\\.997021")
})
