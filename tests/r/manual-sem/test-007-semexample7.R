# Stata 19 Structural Equation Modeling Reference Manual — Example 7
# https://www.stata.com/manuals/semexample7.pdf
#
# Nonrecursive structural model (sem_sm1.dta, correlation-only SSD):
# - sem (r_occasp <- f_occasp r_intel r_ses f_ses) (f_occasp <- r_occasp f_intel f_ses r_ses), cov(e.r_occasp*e.f_occasp) standardized
# - estat stable
# - estat teffects

test_that("SEM Example 7: nonrecursive model, estat stable, estat teffects", {
  res <- run_manual_example(
    c(
      'use "sem_sm1.dta", clear',
      "ssd describe",
      "notes",
      'display "EX7_FIT"',
      "sem (r_occasp <- f_occasp r_intel r_ses f_ses) (f_occasp <- r_occasp f_intel f_ses r_ses), cov(e.r_occasp*e.f_occasp) standardized",
      'display "EX7_LL=" %16.8f e(ll)',
      'display "EX7_STABLE"',
      "estat stable",
      'display "EX7_MOD=" %12.7f r(modulus)',
      'display "EX7_TEFF"',
      "estat teffects"
    ),
    data = "sem_sm1"
  )

  expect_identical(res$status, 0L, info = res$output)

  f <- manual_section(res, "EX7_FIT", "EX7_STABLE")
  expect_manual_num_approx(res, "EX7_LL", -2617.0489, tol = 0.05)
  expect_manual_row_approx(f, "^\\s*f_occasp\\s+", c(0.2773441, 0.1281904, 2.16, 0.031), tol = 5e-3, label = "r_occasp<-f_occasp")
  expect_manual_row_approx(f, "^\\s*r_intel\\s+", c(0.2854766, 0.05, 5.71, 0.000), tol = 5e-3, label = "r_occasp<-r_intel")
  expect_manual_row_approx(f, "^\\s*r_occasp\\s+", c(0.2118102, 0.156297, 1.36, 0.175), tol = 5e-3, label = "f_occasp<-r_occasp")
  expect_manual_row_approx(f, "^\\s*f_intel\\s+", c(0.3693682, 0.0525924, 7.02, 0.000), tol = 5e-3, label = "f_occasp<-f_intel")
  expect_manual_row_approx(f, "e\\.f_occasp\\)", c(-0.2325666, 0.2180087), tol = 1e-2, label = "std cov errors")

  expect_manual_num_approx(res, "EX7_MOD", 0.2423722, tol = 1e-3, label = "stability index")
  st <- manual_section(res, "EX7_STABLE", "EX7_TEFF")
  expect_manual_output_match(st, "All the eigenvalues lie inside the unit circle")

  te <- manual_section(res, "EX7_TEFF")
  expect_manual_output_match(te, "Direct effects")
  expect_manual_output_match(te, "Indirect effects")
  expect_manual_output_match(te, "Total effects")
  expect_manual_row_approx(te, "^\\s*r_intel\\s+", c(0.2854766, 0.0522001), tol = 5e-3, occurrence = 1L, label = "direct r_intel")
  te_ind <- manual_section(res, "Indirect effects", "Total effects")
  te_tot <- manual_section(res, "Total effects")
  expect_manual_row_approx(te_ind, "^\\s*r_intel\\s+", c(0.0178168, 0.0159383), tol = 5e-3, occurrence = 1L, label = "indirect r_intel")
  expect_manual_row_approx(te_tot, "^\\s*r_intel\\s+", c(0.3032933, 0.0509684), tol = 5e-3, occurrence = 1L, label = "total r_intel")
  expect_manual_row_approx(te_tot, "^\\s*f_intel\\s+", c(0.3924207, 0.0502422), tol = 5e-3, occurrence = 2L, label = "total f_intel->f_occasp")
})
