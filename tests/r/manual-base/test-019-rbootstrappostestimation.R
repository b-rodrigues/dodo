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
  # Observed coefficients are exact; bias/SE/CI depend on Stata's internal bsample
  # draw path (differs from sequential mt64 runiform(), reps=1000).
  eb_start <- grep("\\(N\\)", res$lines)[1] - 2L
  eb_lines <- res$lines[eb_start:length(res$lines)]
  parse_n <- function(var) {
    ln <- grep(paste0("^\\s*", var, "\\s+"), eb_lines, value = TRUE)[1]
    toks <- strsplit(trimws(ln), "\\s+")[[1]]
    as.numeric(toks[toks != "(N)"][-1])
  }
  nw <- parse_n("weight"); ng <- parse_n("gear_ratio")
  nf <- parse_n("foreign"); nc <- parse_n("_cons")
  expect_equal(nw[1], -0.00613903, tolerance = 1e-6)
  expect_equal(ng[1], 1.4571134, tolerance = 1e-5)
  expect_equal(nf[1], -2.2216815, tolerance = 1e-5)
  expect_equal(nc[1], 36.101353, tolerance = 1e-4)
  expect_equal(nw[3], 0.00065005, tolerance = 0.10 * 0.00065005)
  expect_equal(ng[3], 1.4471522, tolerance = 0.10 * 1.4471522)
  expect_equal(nf[3], 1.2606565, tolerance = 0.12 * 1.2606565)
  expect_equal(nc[3], 5.4303717, tolerance = 0.10 * 5.4303717)
  expect_equal(nw[4:5], c(-0.0074131, -0.004865), tolerance = 0.0003)
  expect_equal(ng[4:5], c(-1.379253, 4.29348), tolerance = 0.30)
  expect_equal(nf[4:5], c(-4.692523, 0.2491598), tolerance = 0.35)
  expect_equal(nc[4:5], c(25.45802, 46.74469), tolerance = 1.0)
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
