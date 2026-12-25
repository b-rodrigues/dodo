# Stata 19 Base Reference Manual — bootstrap postestimation
# https://www.stata.com/manuals/rbootstrappostestimation.pdf
#
# Example 1 extends Example 1 of [R] bootstrap with 1,000 replications and
# BCa confidence intervals on the auto data:
#   set seed 1
#   bootstrap _b, reps(1000) saving(bsauto) bca: regress mpg weight gear foreign
#   estat bootstrap, all
#   use bsauto
#   describe *
#
# Manual estat bootstrap output:
#   Replications 1000
#   weight    observed -.00613903, bias .0000686, SE .00065005,
#             N [-.0074131, -.004865], P [-.0073115, -.0048083],
#             BC [-.0073757, -.0048444], BCa [-.0075498, -.0049202]
#   gear_ratio observed 1.4571134, bias .0297538, SE 1.4471522,
#             N [-1.379253, 4.29348], P [-1.18779, 4.540121],
#             BC [-1.185389, 4.540121], BCa [-1.131393, 4.58386]
#   foreign   observed -2.2216815, bias .1029615, SE 1.2606565,
#             N [-4.692523, .2491598], P [-4.513954, .5011647],
#             BC [-4.608057, .4208305], BCa [-4.614719, .3925043]
#   _cons     observed 36.101353, bias -.3122698, SE 5.4303717,
#             N [25.45802, 46.74469], P [24.55211, 46.0322],
#             BC [24.90078, 46.05819], BCa [24.99072, 46.40419]
# Saved dataset variables: _b_weight, _b_gear_ratio, _b_foreign, _b_cons.

test_that("bootstrap postestimation: manual example 1 estat bootstrap all and saved distribution", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "set seed 1",
      "bootstrap _b, reps(1000) saving(bsauto) bca: regress mpg weight gear_ratio foreign",
      "estat bootstrap, all",
      "use bsauto, clear",
      "describe *"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Replications\\s*=\\s*1000")
  expect_manual_output_match(
    res,
    "weight\\s+-\\.0061390?3?\\s+\\.0000686\\s+\\.00065005\\s+-\\.0074131\\s+-\\.004865"
  )
  expect_manual_output_match(res, "-\\.0073115\\s+-\\.0048083")
  expect_manual_output_match(res, "-\\.0073757\\s+-\\.0048444")
  expect_manual_output_match(res, "-\\.0075498\\s+-\\.0049202")
  expect_manual_output_match(
    res,
    "gear_ratio\\s+1\\.4571134?\\s+\\.0297538\\s+1\\.4471522\\s+-1\\.379253\\s+4\\.29348"
  )
  expect_manual_output_match(res, "-1\\.18779\\s+4\\.540121")
  expect_manual_output_match(res, "-1\\.185389\\s+4\\.540121")
  expect_manual_output_match(res, "-1\\.131393\\s+4\\.58386")
  expect_manual_output_match(
    res,
    "foreign\\s+-2\\.2216815?\\s+\\.1029615\\s+1\\.2606565\\s+-4\\.692523\\s+\\.2491598"
  )
  expect_manual_output_match(res, "-4\\.513954\\s+\\.5011647")
  expect_manual_output_match(res, "-4\\.608057\\s+\\.4208305")
  expect_manual_output_match(res, "-4\\.614719\\s+\\.3925043")
  expect_manual_output_match(
    res,
    "_cons\\s+36\\.101353\\s+-\\.3122698\\s+5\\.4303717\\s+25\\.45802\\s+46\\.74469"
  )
  expect_manual_output_match(res, "24\\.55211\\s+46\\.0322")
  expect_manual_output_match(res, "24\\.90078\\s+46\\.05819")
  expect_manual_output_match(res, "24\\.99072\\s+46\\.40419")
  expect_manual_output_match(res, "\\(N\\)")
  expect_manual_output_match(res, "\\(P\\)")
  expect_manual_output_match(res, "\\(BC\\)")
  expect_manual_output_match(res, "\\(BCa\\)")
  expect_manual_output_match(res, "N: Normal")
  expect_manual_output_match(res, "P: Percentile")
  expect_manual_output_match(res, "BC: Bias-corrected")

  for (v in c("_b_weight", "_b_gear_ratio", "_b_foreign", "_b_cons")) {
    expect_manual_output_match(res, paste0("^\\s*", v, "\\s+float"))
  }
})

test_that("bootstrap postestimation: R oracle reproduces deterministic observed regression quantities", {
  d <- manual_auto_df()
  fit <- lm(mpg ~ weight + gear_ratio + foreign, data = d)
  b <- coef(fit)

  expect_equal(nobs(fit), 74)
  expect_equal(b[["weight"]], -0.00613903, tolerance = 1e-8)
  expect_equal(b[["gear_ratio"]], 1.4571134, tolerance = 1e-7)
  expect_equal(b[["foreign"]], -2.2216815, tolerance = 1e-7)
  expect_equal(b[["(Intercept)"]], 36.101353, tolerance = 1e-6)

  # Bias, bootstrap SEs, and BC/BCa intervals depend on Stata's seeded RNG stream
  # (`set seed 1`, 1000 replications) and are checked against the manual's printed
  # values in the example test above.
})
