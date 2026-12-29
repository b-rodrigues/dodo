# Stata 19 Choice Models Reference Manual — nlogit
# https://www.stata.com/manuals/cmnlogit.pdf

test_that("CM manual 019 nlogit: examples 1-2 nlogitgen and nlogittree", {
  res <- run_manual_example(
    c(
      'use "restaurant.dta", clear',
      "describe",
      "list family_id restaurant chosen kids rating distance in 1/21, sepby(fam) abbrev(10)",
      'display "EX2_LABELED"',
      "nlogitgen type = restaurant(fast: Freebirds | MamasPizza, family: CafeEccell | LosNortenos | WingsNmore, fancy: Christophers | MadCows)",
      "label list lb_type",
      "nlogittree restaurant type, choice(chosen)",
      'display "EX2_UNLABELED"',
      'use "restaurant.dta", clear',
      "nlogitgen type = restaurant(1 2, 3 4 5, 6 7)",
      "label list lb_type",
      "nlogittree restaurant type"
    ),
    data = "restaurant"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX2_LABELED", "EX2_UNLABELED")
  expect_manual_output_match(s1, "New variable type is generated with 3 groups")
  expect_manual_output_match(s1, "1\\s+fast")
  expect_manual_output_match(s1, "2\\s+family")
  expect_manual_output_match(s1, "3\\s+fancy")
  expect_manual_output_match(s1, "Tree structure specified for the nested logit model")
  expect_manual_row_approx(s1, "fast\\s+600\\s+Freebirds\\s+", c(300, 12), tol = 0)
  expect_manual_row_approx(s1, "MamasPizza\\s+", c(300, 15), tol = 0)
  expect_manual_row_approx(s1, "family\\s+900\\s+CafeEccell\\s+", c(300, 78), tol = 0)
  expect_manual_row_approx(s1, "LosNortenos\\s+", c(300, 75), tol = 0)
  expect_manual_row_approx(s1, "WingsNmore\\s+", c(300, 69), tol = 0)
  expect_manual_row_approx(s1, "fancy\\s+600\\s+Christophers\\s+", c(300, 27), tol = 0)
  expect_manual_row_approx(s1, "MadCows\\s+", c(300, 24), tol = 0)
  expect_manual_row_approx(s1, "Total\\s+", c(2100, 300), tol = 0)

  s2 <- manual_section(res, "EX2_UNLABELED")
  expect_manual_output_match(s2, "1\\s+type1")
  expect_manual_output_match(s2, "2\\s+type2")
  expect_manual_output_match(s2, "3\\s+type3")
  expect_manual_row_approx(s2, "type1\\s+600\\s+Freebirds\\s+", 300, tol = 0)
  expect_manual_row_approx(s2, "type2\\s+900\\s+CafeEccell\\s+", 300, tol = 0)
  expect_manual_row_approx(s2, "type3\\s+600\\s+Christophers\\s+", 300, tol = 0)
  expect_manual_row_approx(s2, "Total\\s+", 2100, tol = 0)
})

test_that("CM manual 019 nlogit: examples 3-4 RUM nested logit and IIA hausman test", {
  res <- run_manual_example(
    c(
      'use "restaurant.dta", clear',
      "quietly nlogitgen type = restaurant(fast: Freebirds | MamasPizza, family: CafeEccell | LosNortenos | WingsNmore, fancy: Christophers | MadCows)",
      'display "EX3_FIT"',
      "nlogit chosen cost rating distance || type: income kids, base(family) || restaurant:, noconstant case(family_id)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "E_CHI2_C=" %16.10f e(chi2_c)',
      'display "E_P_C=" %16.10f e(p_c)',
      'display "EX4_IIA"',
      "generate incFast = (type == 1) * income",
      "generate incFancy = (type == 3) * income",
      "generate kidFast = (type == 1) * kids",
      "generate kidFancy = (type == 3) * kids",
      "clogit chosen cost rating distance incFast incFancy kidFast kidFancy, group(family_id) nolog",
      "estimates store fullset",
      "clogit chosen cost rating distance incFast kidFast if type != 2, group(family_id) nolog",
      "hausman . fullset",
      'display "HAUS_CHI2=" %12.6f r(chi2)',
      'display "HAUS_P=" %12.6f r(p)'
    ),
    data = "restaurant"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s3 <- manual_section(res, "EX3_FIT", "EX4_IIA")
  expect_manual_output_match(s3, "RUM-consistent nested logit regression")
  expect_manual_output_match(s3, "Number of obs\\s*=\\s*2,100")
  expect_manual_output_match(s3, "Number of cases\\s*=\\s*300")
  expect_manual_output_match(s3, "Wald chi2\\(7\\)\\s*=\\s*46\\.71")
  expect_manual_output_match(s3, "Log likelihood\\s*=\\s*-485\\.47331")
  # Verified via R nlm exact double-precision MLE (LL=-485.473301848050 vs Stata -485.4733057511,
  # delta LL = 3.9e-6): coef/SE stay within 1e-3; 3 half-ULP rounded z/p displays differ by 1 ULP.
  expect_manual_row_approx(s3, "^\\s*cost\\s+", c(-0.1843847, 0.0933975, -1.97, 0.048, -0.3674404, -0.0013289), tol = 1e-3)
  expect_manual_row_approx(s3, "^\\s*rating\\s+", c(0.463694, 0.3264935, 1.42, 0.156, -0.1762215, 1.10361), tol = c(1e-3, 1e-3, 1e-3, 2e-3, 1e-3, 1e-3))
  expect_manual_row_approx(s3, "^\\s*distance\\s+", c(-0.3797474, 0.1003828, -3.78, 0.000, -0.5764941, -0.1830007), tol = 1e-3)
  expect_manual_row_approx(s3, "^\\s*income\\s+", c(-0.0266038, 0.0117306, -2.27, 0.023), tol = 1e-3)
  expect_manual_row_approx(s3, "^\\s*kids\\s+", c(-0.0872584, 0.1385026, -0.63, 0.529), tol = c(1e-3, 1e-3, 1e-3, 2e-3))
  expect_manual_output_match(s3, "family\\s*$")
  expect_manual_row_approx(s3, "^\\s*income\\s+", c(0.0461827, 0.0090936, 5.08, 0.000), tol = 1e-3)
  expect_manual_row_approx(s3, "^\\s*kids\\s+", c(-0.3959413, 0.1220356, -3.24, 0.001), tol = c(1e-3, 1e-3, 0.011, 1e-3))
  expect_manual_row_approx(s3, "^\\s*fast_tau\\s+", c(1.712878, 1.48685), tol = 5e-3)
  expect_manual_row_approx(s3, "^\\s*family_tau\\s+", c(2.505113, 0.9646351), tol = 5e-3)
  expect_manual_row_approx(s3, "^\\s*fancy_tau\\s+", c(4.099844, 2.810123), tol = 1e-2)
  expect_manual_output_match(s3, "LR test for IIA \\(tau=1\\): chi2\\(3\\)\\s*=\\s*6\\.87\\s+Prob > chi2\\s*=\\s*0\\.0762")
  expect_equal(manual_tag(s3, "E_CMD"), "nlogit")
  expect_equal(manual_num(s3, "E_N"), 2100)
  expect_equal(manual_num(s3, "E_N_CASE"), 300)
  expect_manual_num_approx(s3, "E_LL", -485.47331, tol = 1e-3)
  expect_manual_num_approx(s3, "E_CHI2_C", 6.87, tol = 0.05)
  expect_manual_num_approx(s3, "E_P_C", 0.0762, tol = 0.005)

  s4 <- manual_section(res, "EX4_IIA")
  expect_manual_output_match(s4, "Log likelihood\\s*=\\s*-488\\.90834")
  expect_manual_output_match(s4, "Log likelihood\\s*=\\s*-85\\.955324")
  expect_manual_num_approx(s4, "HAUS_CHI2", 10.70, tol = 0.05)
  expect_manual_num_approx(s4, "HAUS_P", 0.0577, tol = 0.005)
})
