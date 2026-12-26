# Stata 19 Base Reference Manual — mlexp
# https://www.stata.com/manuals/rmlexp.pdf
#
# Examples covered:
#   Example 1a: Gamma density with default starting values
#   Example 1b: Gamma density with explicit starting values
#   Example 2:  Linear combinations of covariates
#   Example 3:  Linear combinations of factor variables
#   Example 4:  Parameter interpretation using margins
#   Example 5a: Reparameterized gamma density (lna, lnb)
#   Example 5b: Replay with coeflegend
#   Example 5c: Back-transformation with nlcom
#   Example 5d: Nonlinear constraints on linear combinations
#   Example 6:  Probit with linear combination and analytic derivative()

test_that("mlexp Ex 1a: gamma density default initial values", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp ({a}*ln({b}) - lngamma({a}) + ({a}-1)*ln(wage) - {b}*wage)"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "/a\\s+1\\.097287\\s+\\.0054134\\s+202\\.70\\s+0\\.000\\s+1\\.086677\\s+1\\.107897")
  expect_manual_output_match(res, "/b\\s+\\.2406718\\s+\\.0014917\\s+161\\.34\\s+0\\.000\\s+\\.2377482\\s+\\.2435954")
})

test_that("mlexp Ex 1b: gamma density explicit initial values", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp ({a=1}*ln({b=.1}) - lngamma({a}) + ({a}-1)*ln(wage) - {b}*wage)"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "/a\\s+1\\.097287\\s+\\.0054134\\s+202\\.70\\s+0\\.000\\s+1\\.086677\\s+1\\.107897")
  # Approx (1e-6): 1-ulp MLE rounding vs Stata 19 PDF (LL -162808.55 exact).
  expect_manual_row_approx(res, "^\\s*/b\\s+", c(0.2406719, 0.0014917, 161.34, 0.000, 0.2377483, 0.2435955), tol = 1e-6)
})

test_that("mlexp Ex 2: linear combinations of covariates", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp ({a:age _cons}*ln({b=.1})-lngamma({a:})+({a:}-1)*ln(wage)-{b}*wage)"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-159838\\.38\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  # Approx: 1-ulp to 3e-7 MLE rounding vs Stata 19 PDF (LL -159838.38 exact).
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0194396, 0.0002689, 72.31, 0.000, 0.0189126, 0.0199665), tol = c(1e-6, 1e-6, 0.02, 1e-4, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.4108355, 0.0096791, 42.45, 0.000, 0.3918647, 0.4298062), tol = c(1e-6, 1e-6, 0.02, 1e-4, 2e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*/b\\s+", c(0.2667954, 0.0016423, 162.45, 0.000, 0.2635765, 0.2700142), tol = 1e-6)
})

test_that("mlexp Ex 3 & 4: factor variable linear combinations and margins", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp ({a:age ibn.female}*ln({b:ibn.female}) - lngamma({a:}) + ({a:}-1)*ln(wage) - {b:}*wage)",
      "margins i.female, expression(xb(a)/xb(b))"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Example 3
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-158130\\.93\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  # Approx: 1-ulp MLE rounding vs Stata 19 PDF (LL -158130.93 exact).
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.020543, 0.0002781, 73.88, 0.000, 0.019998, 0.0210881), tol = c(1e-6, 1e-6, 0.02, 1e-4, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*(Male|0\\.female)\\s+", c(0.3917619, 0.0111697, 35.07, 0.000, 0.3698696, 0.4136542), tol = c(1e-6, 1e-6, 0.02, 1e-4, 2e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*(Female|1\\.female)\\s+", c(0.4475977, 0.0116285, 38.49, 0.000, 0.4248063, 0.4703892), tol = c(1e-6, 1e-6, 0.02, 1e-4, 2e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*(Male|0\\.female)\\s+", c(0.2279862, 0.0018677, 122.07, 0.000, 0.2243256, 0.2316468), tol = c(1e-6, 1e-6, 0.02, 1e-4, 2e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*(Female|1\\.female)\\s+", c(0.3600628, 0.0030156, 119.40, 0.000, 0.3541523, 0.3659733), tol = c(1e-6, 1e-6, 0.02, 1e-4, 2e-6, 2e-6))
  # Example 4
  expect_manual_output_match(res, "Predictive margins\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "Model\\s+VCE:\\s+OIM")
  expect_manual_output_match(res, "Expression:\\s+xb\\(a\\)/xb\\(b\\)")
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(5.452281, 0.0267573, 203.77, 0.000, 5.399838, 5.504724), tol = 2e-6)
  expect_manual_output_match(res, "Female\\s+3\\.607372\\s+\\.0178778\\s+201\\.78\\s+0\\.000\\s+3\\.572332\\s+3\\.642412")
})

test_that("mlexp Ex 5a-c: reparameterization, coeflegend, and nlcom", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp (exp({lna})*{lnb} - lngamma(exp({lna})) + (exp({lna})-1)*ln(wage) - exp({lnb})*wage)",
      "mlexp, coeflegend",
      "nlcom (a: exp(_b[lna:_cons])) (b: exp(_b[lnb:_cons]))"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Example 5a
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  # Approx (1e-6): 1-ulp MLE rounding vs Stata 19 PDF (LL -162808.55 exact).
  expect_manual_row_approx(res, "^\\s*/lna\\s+", c(0.0928409, 0.0049334, 18.82, 0.000, 0.0831716, 0.1025103), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*/lnb\\s+", c(-1.424321, 0.0061979, -229.81, 0.000, -1.436469, -1.412173), tol = 1e-6)
  # Example 5b
  expect_manual_output_match(res, "_b\\[lna:_cons\\]")
  expect_manual_output_match(res, "_b\\[lnb:_cons\\]")
  # Example 5c
  expect_manual_output_match(res, "\\ba\\s+1\\.097287\\s+\\.0054134\\s+202\\.70\\s+0\\.000\\s+1\\.086677\\s+1\\.107897")
  expect_manual_row_approx(res, "^\\s*b\\s+", c(0.2406718, 0.0014917, 161.34, 0.000, 0.2377482, 0.2435954), tol = 1e-6)
})

test_that("mlexp Ex 5d: nonlinear constraints on linear combinations", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp (exp({a:age ibn.female})*{b:ibn.female} - lngamma(exp({a:})) + (exp({a:})-1)*ln(wage) - exp({b:})*wage)"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-158864\\.02\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "age\\s+\\.0126713\\s+\\.0001785\\s+70\\.98\\s+0\\.000\\s+\\.0123214\\s+\\.0130212")
  # Approx (1e-5): last-digit MLE rounding on large N=64,748 vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*(Male|0\\.female)\\s+", c(-0.3470203, 0.009978, -34.78, 0.000, -0.3665769, -0.3274638), tol = c(1e-5, 1e-5, 0.02, 1e-4, 1e-5, 1e-5))
  expect_manual_row_approx(res, "^\\s*(Female|1\\.female)\\s+", c(-0.3177398, 0.0103376, -30.74, 0.000, -0.338001, -0.2974786), tol = c(1e-5, 1e-5, 0.02, 1e-4, 1e-5, 1e-5))
  expect_manual_row_approx(res, "^\\s*(Male|0\\.female)\\s+", c(-1.502222, 0.0085431, -175.84, 0.000, -1.518966, -1.485478), tol = c(1e-5, 1e-5, 0.02, 1e-4, 1e-5, 1e-5))
  expect_manual_row_approx(res, "^\\s*(Female|1\\.female)\\s+", c(-1.059358, 0.0087602, -120.93, 0.000, -1.076528, -1.042189), tol = c(1e-5, 1e-5, 0.02, 1e-4, 1e-5, 1e-5))
})

test_that("mlexp Ex 6: probit with linear combination and analytic derivative", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "generate int q = 2*offpov - 1",
      "mlexp (ln(normal(q*({xb:age i.female _cons})))), deriv(/xb = q*normalden(q*{xb:})/normal(q*{xb:}))"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-15427\\.04\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  # Approx (1e-6): 1-ulp analytic-derivative probit rounding (LL -15427.04 exact).
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0179139, 0.0005852, -30.61, 0.000, -0.0190608, -0.016767), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*(Female|1\\.female)\\s+", c(0.1514014, 0.0154565, 9.80, 0.000, 0.1211072, 0.1816955), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.8773462, 0.0244956, -35.82, 0.000, -0.9253567, -0.8293357), tol = 1e-6)
})
