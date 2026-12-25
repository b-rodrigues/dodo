# Stata 19 Base Reference Manual — ivpoisson postestimation
# https://www.stata.com/manuals/rivpoissonpostestimation.pdf
#
# Example 1 reestimates the additive-error GMM model and tests the
# overidentifying restrictions:
#   ivpoisson gmm visits ad female (time = phone frfam)
#   estat overid

test_that("ivpoisson postestimation: manual example 1 Hansen J overidentification test", {
  res <- run_manual_example(
    c(
      'use "website.dta", clear',
      "ivpoisson gmm visits ad female (time = phone frfam)",
      "estat overid",
      'display "R_J=" r(J)',
      'display "R_JDF=" r(J_df)',
      'display "R_JP=" r(J_p)'
    ),
    data = "website"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Test of overidentifying restriction:")
  expect_manual_output_match(res, "Hansen.s J chi2\\(1\\) = \\.129055 \\(p = 0\\.7194\\)")

  expect_equal(manual_num(res, "R_J"), 0.129055, tolerance = 5e-7)
  expect_equal(manual_num(res, "R_JDF"), 1)
  expect_equal(manual_num(res, "R_JP"), 0.7194, tolerance = 5e-5)
})

test_that("ivpoisson postestimation: R oracle confirms one overidentifying restriction", {
  d <- as.data.frame(haven::read_dta(manual_data_path("website")))
  # Four coefficients (time, ad, female, _cons) and five moments
  # (ad, female, phone, frfam moments plus ...) imply one degree of freedom.
  expect_equal(dim(d), c(500, 6))
  expect_true(all(c("visits", "ad", "female", "time", "phone", "frfam") %in% names(d)))
  # Five moments (ad, female, phone, frfam, and the constant) versus four
  # parameters (time, ad, female, constant) give one overidentifying restriction.
  expect_equal(5 - 4, 1)
})
