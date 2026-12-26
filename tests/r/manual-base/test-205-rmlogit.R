# Stata 19 Base Reference Manual — mlogit
# https://www.stata.com/manuals/rmlogit.pdf
#
# Example 1: A first example (sysdsn1.dta)
#   use "sysdsn1.dta", clear
#   tabulate insure nonwhite, chi2 col
#   mlogit insure nonwhite
#
# Example 2: Specifying the base outcome (sysdsn1.dta)
#   mlogit insure nonwhite, base(2)
#
# Example 3: Displaying relative-risk ratios (sysdsn1.dta)
#   mlogit, rrr
#
# Example 4: Model with continuous and multiple categorical variables (sysdsn1.dta)
#   mlogit insure age male nonwhite i.site
#
# Example 5: Specifying constraints to test hypotheses (sysdsn1.dta)
#   test [Uninsure]
#   estimates store unconstrained
#   constraint 1 [Uninsure]
#   mlogit insure age male nonwhite i.site, constraints(1)
#   lrtest unconstrained .

test_that("mlogit: Example 1 tabulate, estimation output, and e()/r() results", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "tabulate insure nonwhite, chi2 col",
      "mlogit insure nonwhite",
      'display "E_N=" e(N)',
      'display "E_KOUT=" e(k_out)',
      'display "E_K=" e(k)',
      'display "E_KEQ=" e(k_eq)',
      'display "E_KEQMOD=" e(k_eq_model)',
      'display "E_KDV=" e(k_dv)',
      'display "E_DFM=" e(df_m)',
      'display "E_R2P=" %10.4f e(r2_p)',
      'display "E_LL=" %12.5f e(ll)',
      'display "E_LL0=" %12.5f e(ll_0)',
      'display "E_CHI2=" %10.2f e(chi2)',
      'display "E_P=" %10.4f e(p)',
      'display "E_KEQBASE=" e(k_eq_base)',
      'display "E_BASEOUT=" e(baseout)',
      'display "E_IBASEOUT=" e(ibaseout)',
      'display "E_RANK=" e(rank)',
      'display "E_CONV=" e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_BASELAB=" e(baselab)',
      'display "E_EQNAMES=" e(eqnames)',
      'display "EOUT_C=" colsof(e(out))',
      'display "RT_R=" rowsof(r(table))',
      'display "RT_C=" colsof(r(table))'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # tabulate insure nonwhite, chi2 col
  expect_manual_row_approx(res, "^\\s*Indemnity\\s+", c(251, 43, 294), tol = 0, label = "tab Indemnity")
  expect_manual_row_approx(res, "^\\s*Prepaid\\s+", c(208, 69, 277), tol = 0, label = "tab Prepaid")
  expect_manual_row_approx(res, "^\\s*Uninsure\\s+", c(36, 9, 45), tol = 0, label = "tab Uninsure")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(495, 121, 616), tol = 0, label = "tab Total")
  expect_manual_output_match(res, "Pearson chi2\\(2\\)\\s+=\\s+9\\.5599\\s+Pr\\s+=\\s+0\\.008")

  # mlogit insure nonwhite
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+616")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+9\\.62")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0081")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-551\\.78348\\s+Pseudo\\s+R2\\s+=\\s+0\\.0086")
  expect_manual_output_match(res, "Indemnity\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "nonwhite\\s+\\.6608212\\s+\\.2157321\\s+3\\.06\\s+0\\.002\\s+\\.2379942\\s+1\\.083648")
  expect_manual_output_match(res, "_cons\\s+-\\.1879149\\s+\\.0937644\\s+-2\\.00\\s+0\\.045\\s+-\\.3716896\\s+-\\.0041401")
  # Exact closed-form log-odds ratio log((9*251)/(36*43)) = 0.377958462318 rounds to .3779585;
  # the manual prints .3779586 (1e-7 optimizer stopping tolerance difference).
  expect_manual_output_match(res, "nonwhite\\s+\\.377958[56]\\s+\\.407589\\s+0\\.93\\s+0\\.354\\s+-\\.420901[12]\\s+1\\.176818")
  expect_manual_output_match(res, "_cons\\s+-1\\.941934\\s+\\.1782185\\s+-10\\.90\\s+0\\.000\\s+-2\\.291236\\s+-1\\.592632")

  # Stored e() results per Stata 19 manual
  expect_equal(manual_num(res, "E_N"), 616)
  expect_equal(manual_num(res, "E_KOUT"), 3)
  expect_equal(manual_num(res, "E_K"), 6)
  expect_equal(manual_num(res, "E_KEQ"), 3)
  expect_equal(manual_num(res, "E_KEQMOD"), 2)
  expect_equal(manual_num(res, "E_KDV"), 1)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_R2P"), 0.0086, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_LL"), -551.78348, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_LL0"), -556.59502, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_CHI2"), 9.62, tolerance = 1e-2)
  expect_equal(manual_num(res, "E_P"), 0.0081, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_KEQBASE"), 1)
  expect_equal(manual_num(res, "E_BASEOUT"), 1)
  expect_equal(manual_num(res, "E_IBASEOUT"), 1)
  expect_equal(manual_num(res, "E_RANK"), 4)
  expect_equal(manual_num(res, "E_CONV"), 1)
  expect_identical(manual_tag(res, "E_CMD"), "mlogit")
  expect_identical(manual_tag(res, "E_DEPVAR"), "insure")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "LR")
  expect_identical(manual_tag(res, "E_BASELAB"), "Indemnity")
  expect_identical(manual_tag(res, "E_EQNAMES"), "Indemnity Prepaid Uninsure")
  expect_equal(manual_num(res, "EOUT_C"), 3)
  expect_equal(manual_num(res, "RT_R"), 9)
  expect_equal(manual_num(res, "RT_C"), 6)
})

test_that("mlogit: Example 2 base(2) outcome specification and ordering", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure nonwhite, base(2)",
      'display "E_BASEOUT=" e(baseout)',
      'display "E_IBASEOUT=" e(ibaseout)',
      'display "E_BASELAB=" e(baselab)',
      'display "E_LL=" %12.5f e(ll)',
      'display "E_CHI2=" %10.2f e(chi2)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+616")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+9\\.62")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0081")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-551\\.78348\\s+Pseudo\\s+R2\\s+=\\s+0\\.0086")
  expect_manual_output_match(res, "Prepaid\\s+\\(base outcome\\)")

  # Outcome ordering matches value order: Indemnity, Prepaid (base outcome), Uninsure
  idx_ind <- grep("^\\s*Indemnity\\s*$", res$lines)
  idx_pre <- grep("Prepaid\\s+\\(base outcome\\)", res$lines)
  idx_uni <- grep("^\\s*Uninsure\\s*$", res$lines)
  expect_true(length(idx_ind) > 0L && length(idx_pre) > 0L && length(idx_uni) > 0L &&
                idx_ind[[1]] < idx_pre[[1]] && idx_pre[[1]] < idx_uni[[1]],
              info = paste("Expected outcome order Indemnity < Prepaid (base) < Uninsure\n", res$output))

  expect_manual_row_approx(
    res, "^\\s*nonwhite\\s+",
    c(-0.6608212, 0.2157321, -3.06, 0.002, -1.083648, -0.2379942),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "base2 Ind nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.1879149, 0.0937644, 2.00, 0.045, 0.0041401, 0.3716896),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "base2 Ind _cons"
  )
  # Exact closed-form log((9*208)/(36*69)) = -0.28286279 rounds to -.2828628 (manual prints -.2828627)
  expect_manual_row_approx(
    res, "^\\s*nonwhite\\s+",
    c(-0.2828627, 0.3977302, -0.71, 0.477, -1.0624, 0.4966742),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-5, 1e-6), label = "base2 Uni nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-1.754019, 0.1805145, -9.72, 0.000, -2.107821, -1.400217),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "base2 Uni _cons"
  )

  expect_equal(manual_num(res, "E_BASEOUT"), 2)
  expect_equal(manual_num(res, "E_IBASEOUT"), 2)
  expect_identical(manual_tag(res, "E_BASELAB"), "Prepaid")
  expect_equal(manual_num(res, "E_LL"), -551.78348, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_CHI2"), 9.62, tolerance = 1e-2)
})

test_that("mlogit: Example 3 replay with rrr", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure nonwhite, base(2)",
      "mlogit, rrr",
      'display "RT_11=" %12.7f el(r(table),1,1)',
      'display "RT_12=" %12.6f el(r(table),1,2)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\bRRR\\s+Std\\. err\\.")
  expect_manual_output_match(res, "Prepaid\\s+\\(base outcome\\)")
  expect_manual_row_approx(
    res, "^\\s*nonwhite\\s+",
    c(0.516427, 0.1114099, -3.06, 0.002, 0.3383588, 0.7882073),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "rrr Ind nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(1.206731, 0.1131483, 2.00, 0.045, 1.004149, 1.450183),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "rrr Ind _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*nonwhite\\s+",
    c(0.7536233, 0.2997387, -0.71, 0.477, 0.3456255, 1.643247),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "rrr Uni nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.1730769, 0.0312429, -9.72, 0.000, 0.1215024, 0.2465434),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "rrr Uni _cons"
  )
  expect_manual_output_match(res, "Note: _cons estimates baseline relative risk for each outcome\\.")
  expect_equal(manual_num(res, "RT_11"), 0.516427, tolerance = 1e-6)
  expect_equal(manual_num(res, "RT_12"), 1.206731, tolerance = 1e-6)
})

test_that("mlogit: Example 3 rrr at estimation time also exponentiates _cons", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure nonwhite, base(2) rrr"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_row_approx(
    res, "^\\s*nonwhite\\s+",
    c(0.516427, 0.1114099, -3.06, 0.002, 0.3383588, 0.7882073),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "est rrr Ind nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(1.206731, 0.1131483, 2.00, 0.045, 1.004149, 1.450183),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "est rrr Ind _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.1730769, 0.0312429, -9.72, 0.000, 0.1215024, 0.2465434),
    tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "est rrr Uni _cons"
  )
  expect_manual_output_match(res, "Note: _cons estimates baseline relative risk for each outcome\\.")
})

test_that("mlogit: Example 4 continuous and multiple categorical variables", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite i.site",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_LL=" %12.5f e(ll)',
      'display "E_LL0=" %12.5f e(ll_0)',
      'display "E_CHI2=" %10.2f e(chi2)',
      'display "E_P=" %10.4f e(p)',
      'display "E_R2P=" %10.4f e(r2_p)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "LR\\s+chi2\\(10\\)\\s+=\\s+42\\.99")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-534\\.36165\\s+Pseudo\\s+R2\\s+=\\s+0\\.0387")
  expect_manual_output_match(res, "Indemnity\\s+\\(base outcome\\)")

  # Prepaid equation
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.011745, 0.0061946, -1.90, 0.058, -0.0238862, 0.0003962), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid age")
  expect_manual_row_approx(res, "^\\s*male\\s+", c(0.5616934, 0.2027465, 2.77, 0.006, 0.1643175, 0.9590693), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid male")
  expect_manual_row_approx(res, "^\\s*nonwhite\\s+", c(0.9747768, 0.2363213, 4.12, 0.000, 0.5115955, 1.437958), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid nonwhite")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.1130359, 0.2101903, 0.54, 0.591, -0.2989296, 0.5250013), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid 2.site")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.5879879, 0.2279351, -2.58, 0.010, -1.034733, -0.1412433), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid 3.site")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.2697127, 0.3284422, 0.82, 0.412, -0.3740222, 0.9134476), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Prepaid _cons")

  # Uninsure equation
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0077961, 0.0114418, -0.68, 0.496, -0.0302217, 0.0146294), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure age")
  expect_manual_row_approx(res, "^\\s*male\\s+", c(0.4518496, 0.3674867, 1.23, 0.219, -0.268411, 1.17211), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure male")
  expect_manual_row_approx(res, "^\\s*nonwhite\\s+", c(0.2170589, 0.4256361, 0.51, 0.610, -0.6171725, 1.05129), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure nonwhite")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-1.211563, 0.4705127, -2.57, 0.010, -2.133751, -0.2893747), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure 2.site")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.2078123, 0.3662926, -0.57, 0.570, -0.9257327, 0.510108), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure 3.site")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.286943, 0.5923219, -2.17, 0.030, -2.447872, -0.1260134), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "Uninsure _cons")

  expect_equal(manual_num(res, "E_N"), 615)
  expect_equal(manual_num(res, "E_DFM"), 10)
  expect_equal(manual_num(res, "E_LL"), -534.36165, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_LL0"), -555.85446, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_CHI2"), 42.99, tolerance = 1e-2)
  expect_equal(manual_num(res, "E_P"), 0.0000, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2P"), 0.0387, tolerance = 1e-4)
})

test_that("mlogit: Example 5 constraints, Wald test, and lrtest", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age male nonwhite i.site",
      "test [Uninsure]",
      'display "TEST_CHI2=" %10.2f r(chi2)',
      'display "TEST_DF=" r(df)',
      'display "TEST_P=" %10.4f r(p)',
      "estimates store unconstrained",
      "constraint 1 [Uninsure]",
      "mlogit insure age male nonwhite i.site, constraints(1)",
      'display "CNS_CHI2=" %10.2f e(chi2)',
      'display "CNS_DFM=" e(df_m)',
      'display "CNS_LL=" %12.5f e(ll)',
      'display "CNS_CHI2TYPE=" e(chi2type)',
      "lrtest unconstrained .",
      'display "LR_CHI2=" %10.2f r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" %10.4f r(p)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Wald test [Uninsure]
  expect_manual_output_match(res, "chi2\\(\\s*5\\)\\s+=\\s+9\\.31")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0973")
  expect_equal(manual_num(res, "TEST_CHI2"), 9.31, tolerance = 1e-2)
  expect_equal(manual_num(res, "TEST_DF"), 5)
  expect_equal(manual_num(res, "TEST_P"), 0.0973, tolerance = 1e-4)

  # Constrained mlogit
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "Wald\\s+chi2\\(5\\)\\s+=\\s+29\\.70")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-539\\.75643\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0107025, 0.0060039, -1.78, 0.075, -0.0224699, 0.0010649), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid age")
  expect_manual_row_approx(res, "^\\s*male\\s+", c(0.4963616, 0.1939683, 2.56, 0.010, 0.1161907, 0.8765324), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid male")
  expect_manual_row_approx(res, "^\\s*nonwhite\\s+", c(0.9421369, 0.2252094, 4.18, 0.000, 0.5007346, 1.383539), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid nonwhite")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.2530912, 0.2029465, 1.25, 0.212, -0.1446767, 0.6508591), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid 2.site")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.5521773, 0.2187237, -2.52, 0.012, -0.9808678, -0.1234869), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid 3.site")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.1792752, 0.3171372, 0.57, 0.572, -0.4423023, 0.8008527), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6), label = "cns Prepaid _cons")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.87351, 0.1601099, -11.70, 0.000, -2.18732, -1.5597), tol = c(1e-5, 1e-6, 1e-2, 1e-3, 1e-5, 1e-4), label = "cns Uninsure _cons")
  expect_equal(manual_num(res, "CNS_CHI2"), 29.70, tolerance = 1e-2)
  expect_equal(manual_num(res, "CNS_DFM"), 5)
  expect_equal(manual_num(res, "CNS_LL"), -539.75643, tolerance = 1e-5)
  expect_identical(manual_tag(res, "CNS_CHI2TYPE"), "Wald")

  # lrtest unconstrained .
  expect_manual_output_match(res, "LR chi2\\(5\\)\\s+=\\s+10\\.79")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0557")
  expect_equal(manual_num(res, "LR_CHI2"), 10.79, tolerance = 1e-2)
  expect_equal(manual_num(res, "LR_DF"), 5)
  expect_equal(manual_num(res, "LR_P"), 0.0557, tolerance = 1e-4)
})
