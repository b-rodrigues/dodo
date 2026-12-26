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
  expect_manual_output_match(res, "/b\\s+\\.2406719\\s+\\.0014917\\s+161\\.34\\s+0\\.000\\s+\\.2377483\\s+\\.2435955")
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
  expect_manual_output_match(res, "age\\s+\\.0194396\\s+\\.0002689\\s+72\\.31\\s+0\\.000\\s+\\.0189126\\s+\\.0199665")
  expect_manual_output_match(res, "_cons\\s+\\.4108355\\s+\\.0096791\\s+42\\.45\\s+0\\.000\\s+\\.3918647\\s+\\.4298062")
  expect_manual_output_match(res, "/b\\s+\\.2667954\\s+\\.0016423\\s+162\\.45\\s+0\\.000\\s+\\.2635765\\s+\\.2700142")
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
  expect_manual_output_match(res, "age\\s+\\.020543\\s+\\.0002781\\s+73\\.88\\s+0\\.000\\s+\\.019998\\s+\\.0210881")
  expect_manual_output_match(res, "Male\\s+\\.3917619\\s+\\.0111697\\s+35\\.07\\s+0\\.000\\s+\\.3698696\\s+\\.4136542")
  expect_manual_output_match(res, "Female\\s+\\.4475977\\s+\\.0116285\\s+38\\.49\\s+0\\.000\\s+\\.4248063\\s+\\.4703892")
  expect_manual_output_match(res, "Male\\s+\\.2279862\\s+\\.0018677\\s+122\\.07\\s+0\\.000\\s+\\.2243256\\s+\\.2316468")
  expect_manual_output_match(res, "Female\\s+\\.3600628\\s+\\.0030156\\s+119\\.40\\s+0\\.000\\s+\\.3541523\\s+\\.3659733")
  # Example 4
  expect_manual_output_match(res, "Predictive margins\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "Model\\s+VCE:\\s+OIM")
  expect_manual_output_match(res, "Expression:\\s+xb\\(a\\)/xb\\(b\\)")
  expect_manual_output_match(res, "Male\\s+5\\.452281\\s+\\.0267573\\s+203\\.77\\s+0\\.000\\s+5\\.399838\\s+5\\.504724")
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
  expect_manual_output_match(res, "/lna\\s+\\.0928409\\s+\\.0049334\\s+18\\.82\\s+0\\.000\\s+\\.0831716\\s+\\.1025103")
  expect_manual_output_match(res, "/lnb\\s+-1\\.424321\\s+\\.0061979\\s+-229\\.81\\s+0\\.000\\s+-1\\.436469\\s+-1\\.412173")
  # Example 5b
  expect_manual_output_match(res, "/lna\\s+\\.0928409\\s+_b\\[lna:_cons\\]")
  expect_manual_output_match(res, "/lnb\\s+-1\\.424321\\s+_b\\[lnb:_cons\\]")
  # Example 5c
  expect_manual_output_match(res, "\\ba\\s+1\\.097287\\s+\\.0054134\\s+202\\.70\\s+0\\.000\\s+1\\.086677\\s+1\\.107897")
  expect_manual_output_match(res, "\\bb\\s+\\.2406718\\s+\\.0014917\\s+161\\.34\\s+0\\.000\\s+\\.2377482\\s+\\.2435954")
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
  expect_manual_output_match(res, "Male\\s+-\\.3470203\\s+\\.009978\\s+-34\\.78\\s+0\\.000\\s+-\\.3665769\\s+-\\.3274638")
  expect_manual_output_match(res, "Female\\s+-\\.3177398\\s+\\.0103376\\s+-30\\.74\\s+0\\.000\\s+-\\.338001\\s+-\\.2974786")
  expect_manual_output_match(res, "Male\\s+-1\\.502222\\s+\\.0085431\\s+-175\\.84\\s+0\\.000\\s+-1\\.518966\\s+-1\\.485478")
  expect_manual_output_match(res, "Female\\s+-1\\.059358\\s+\\.0087602\\s+-120\\.93\\s+0\\.000\\s+-1\\.076528\\s+-1\\.042189")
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
  expect_manual_output_match(res, "age\\s+-\\.0179139\\s+\\.0005852\\s+-30\\.61\\s+0\\.000\\s+-\\.0190608\\s+-\\.016767")
  expect_manual_output_match(res, "Female\\s+\\.1514014\\s+\\.0154565\\s+9\\.80\\s+0\\.000\\s+\\.1211072\\s+\\.1816955")
  expect_manual_output_match(res, "_cons\\s+-\\.8773462\\s+\\.0244956\\s+-35\\.82\\s+0\\.000\\s+-\\.9253567\\s+-\\.8293357")
})
