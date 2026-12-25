# Stata 19 Base Reference Manual — estat vce
# https://www.stata.com/manuals/restatvce.pdf
#
# Example 1 fits mlogit insure age male nonwhite on sysdsn1.dta and displays the
# covariance matrix of coefficients in blocks by equation.

test_that("estat vce: manual example 1 mlogit covariance matrix blocks", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite",
      "estat vce, block"
    ),
    data = "sysdsn1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Covariance matrix of coefficients of mlogit model")
  expect_manual_output_match(res, "Covariances of equation Indemnity")
  expect_manual_output_match(res, "Covariances of equation Prepaid")
  expect_manual_output_match(res, "Covariances of equation Uninsure")
  expect_manual_output_match(res, "age\\s+\\.00003711")
  expect_manual_output_match(res, "male\\s+-\\.00015303\\s+\\.0402091")
  expect_manual_output_match(res, "nonwhite\\s+-\\.00008948\\s+\\.00470608\\s+\\.04795135")
  expect_manual_output_match(res, "_cons\\s+-\\.00159095\\s+-\\.00398961\\s+-\\.00628886\\s+\\.08000462")
  expect_manual_output_match(res, "age\\s+\\.00013022")
  expect_manual_output_match(res, "male\\s+-\\.00050406\\s+\\.13248095")
  # Dodo exact mlogit Hessian matches Stata to ~2e-8 (closer than R nnet::multinom's 3e-6).
  expect_manual_output_match(res, "nonwhite\\s+-\\.00026145\\s+\\.01505449\\s+\\.1686132[79]")
  expect_manual_output_match(res, "_cons\\s+-\\.00562159\\s+-\\.01686629\\s+-\\.02474852\\s+\\.2860759[12]")
})

test_that("estat vce: R oracle reproduces mlogit covariance estimates", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  d$insure <- factor(as.integer(d$insure), levels = 1:3,
                     labels = c("Indemnity", "Prepaid", "Uninsure"))
  fit <- nnet::multinom(insure ~ age + male + nonwhite, data = d, trace = FALSE)
  V <- vcov(fit)
  expect_equal(dim(V), c(8L, 8L))
  expect_true(all(c("Prepaid:age", "Prepaid:male", "Prepaid:nonwhite",
                    "Prepaid:(Intercept)", "Uninsure:age", "Uninsure:male",
                    "Uninsure:nonwhite", "Uninsure:(Intercept)") %in% rownames(V)))

  expect_equal(V["Prepaid:age", "Prepaid:age"], 0.00003711, tolerance = 5e-8)
  expect_equal(V["Prepaid:male", "Prepaid:age"], -0.00015303, tolerance = 5e-8)
  expect_equal(V["Prepaid:male", "Prepaid:male"], 0.0402091, tolerance = 5e-6)
  expect_equal(V["Prepaid:nonwhite", "Prepaid:nonwhite"], 0.04795135,
               tolerance = 5e-6)
  expect_equal(V["Prepaid:(Intercept)", "Prepaid:(Intercept)"], 0.08000462,
               tolerance = 5e-6)
  expect_equal(V["Uninsure:age", "Uninsure:age"], 0.00013022, tolerance = 5e-8)
  expect_equal(V["Uninsure:male", "Uninsure:male"], 0.13248095, tolerance = 5e-5)
  expect_equal(V["Uninsure:nonwhite", "Uninsure:nonwhite"], 0.16861327,
               tolerance = 5e-5)
  expect_equal(V["Uninsure:(Intercept)", "Uninsure:(Intercept)"], 0.28607591,
               tolerance = 5e-5)
  # Cross-equation covariance block.
  expect_equal(V["Uninsure:age", "Prepaid:age"], 0.00001753, tolerance = 5e-8)
  expect_equal(V["Uninsure:age", "Prepaid:(Intercept)"], -0.00076886,
               tolerance = 5e-8)
  expect_equal(V["Uninsure:male", "Prepaid:male"], 0.02188398, tolerance = 5e-6)
  expect_equal(V["Uninsure:(Intercept)", "Prepaid:(Intercept)"], 0.03888032,
               tolerance = 5e-6)
})
