# Stata 19 Base Reference Manual — ml
# https://www.stata.com/manuals/rml.pdf
#
# Covers Remarks and examples + Stored results (from [R] Maximize):
#   - Example 1: Method lf (myprobit on auto.dta), printed output, ml display,
#     ml check, ml query, ml count, ml search, ml clear, and e() stored results.
#   - Example 2: Method lf for two-equation, two-dependent-variable model
#     (myweib on cancer.dta) using /s and () equation notation.
#   - Example 3: Method d0 (weib0 on cancer.dta) using mleval and mlsum.
#   - Example 4: Method d1 (weib1 on cancer.dta) using mleval, mlsum, mlvecsum
#     (and d1debug).
#   - Example 5: Method d2 (weib2 on cancer.dta) using mleval, mlsum, mlvecsum,
#     mlmatsum (and d2debug).
#   - Example 6: Method lf1 with vce(robust) (weib1 on cancer.dta) and robust
#     variance e() checks.
#   - Method lf2 evaluator (mylf2probit adapted from Example 7, which in the
#     manual uses a placeholder survey dataset q1/x1-x3/psuid/w/strid/sub).
#   - ml score and ml maximize without a defined model (r(119)).

weib_check_output <- function(res) {
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*48")
  expect_manual_output_match(res, "Wald\\s+chi2\\(3\\)\\s*=\\s*35\\.25")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-110\\.2673[56]")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(
    res, "^\\s*(?:Other|2\\.drug)\\s*\\|?",
    c(1.012966, 0.2903917, 3.49, 0.000, 0.4438086, 1.582123),
    tol = c(5e-6, 5e-6, 0.01, 0, 5e-6, 5e-6),
    label = "drug=Other (2.drug)"
  )
  expect_manual_row_approx(
    res, "^\\s*(?:NA|3\\.drug)\\s*\\|?",
    c(1.45917, 0.2821195, 5.17, 0.000, 0.9062261, 2.012114),
    tol = c(5e-6, 5e-6, 0.01, 0, 5e-6, 5e-6),
    label = "drug=NA (3.drug)"
  )
  expect_manual_row_approx(
    res, "^\\s*age\\s*\\|?",
    c(-0.0671728, 0.0205688, -3.27, 0.001, -0.1074868, -0.0268587),
    tol = c(5e-6, 5e-6, 0.01, 0, 5e-6, 5e-6),
    label = "age"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s*\\|?",
    c(6.060723, 1.152845, 5.26, 0.000, 3.801188, 8.320259),
    tol = c(5e-5, 5e-5, 0.01, 0, 1e-4, 1e-4),
    label = "_cons"
  )
}

test_that("ml: example 1 method lf output and core stored results", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight)",
      "ml maximize",
      'display "E_N=" e(N)',
      'display "E_K=" e(k)',
      'display "E_K_EQ=" e(k_eq)',
      'display "E_K_EQ_MODEL=" e(k_eq_model)',
      'display "E_K_DV=" e(k_dv)',
      'display "E_DF_M=" e(df_m)',
      'display "E_LL=" %14.8f e(ll)',
      'display "E_CHI2=" %10.6f e(chi2)',
      'display "E_P=" %12.8f e(p)',
      'display "E_RANK=" e(rank)',
      'display "E_IC=" e(ic)',
      'display "E_RC=" e(rc)',
      'display "E_CONVERGED=" e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_VCE=" e(vce)',
      'display "E_ML_METHOD=" e(ml_method)',
      'display "E_USER=" e(user)',
      'display "E_PROPERTIES=" e(properties)',
      'display "E_B_ROWS=" rowsof(e(b)) " E_B_COLS=" colsof(e(b))',
      'display "E_V_ROWS=" rowsof(e(V)) " E_V_COLS=" colsof(e(V))',
      'display "B_MPG=" %12.7f _b[mpg]',
      'display "SE_MPG=" %12.7f _se[mpg]',
      'display "B_WT=" %12.7f _b[weight]',
      'display "SE_WT=" %12.7f _se[weight]',
      'display "B_CONS=" %12.7f _b[_cons]',
      'display "SE_CONS=" %12.7f _se[_cons]',
      "quietly count if e(sample)",
      'display "ESAMP_N=" r(N)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*20\\.75")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-26\\.844189")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0000")
  # Tight per-column tolerances: ml optimizer stopping tolerance vs Stata 19 PDF.
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|",
    c(-0.1039503, 0.0515689, -2.02, 0.044, -0.2050235, -0.0028772),
    tol = c(2e-6, 2e-7, 0, 0, 2e-6, 1e-6),
    label = "mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*weight\\s*\\|",
    c(-0.0023355, 0.0005661, -4.13, 0.000, -0.003445, -0.0012261),
    tol = c(2e-7, 0, 0, 0, 0, 0),
    label = "weight"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s*\\|",
    c(8.275464, 2.554142, 3.24, 0.001, 3.269438, 13.28149),
    tol = c(1e-4, 2e-5, 0, 0, 5e-5, 1e-4),
    label = "_cons"
  )

  # Stored results from [R] Maximize.
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_K"), 3)
  expect_equal(manual_num(res, "E_K_EQ"), 1)
  expect_equal(manual_num(res, "E_K_EQ_MODEL"), 1)
  expect_equal(manual_num(res, "E_K_DV"), 1)
  expect_equal(manual_num(res, "E_DF_M"), 2)
  expect_equal(manual_num(res, "E_LL"), -26.844189, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_CHI2"), 20.75, tolerance = 0.01)
  expect_equal(manual_num(res, "E_P"), 3.117e-5, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_RANK"), 3)
  expect_true(is.finite(manual_num(res, "E_IC")) && manual_num(res, "E_IC") >= 1)
  expect_equal(manual_num(res, "E_RC"), 0)
  expect_equal(manual_num(res, "E_CONVERGED"), 1)
  expect_identical(manual_tag(res, "E_CMD"), "ml")
  expect_identical(manual_tag(res, "E_DEPVAR"), "foreign")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_identical(manual_tag(res, "E_ML_METHOD"), "lf")
  expect_identical(manual_tag(res, "E_USER"), "myprobit")
  expect_identical(manual_tag(res, "E_PROPERTIES"), "b V")
  expect_equal(manual_num(res, "ESAMP_N"), 74)
  expect_equal(manual_num(res, "B_MPG"), -0.1039503, tolerance = 2e-6)
  expect_equal(manual_num(res, "SE_MPG"), 0.0515689, tolerance = 2e-7)
  expect_equal(manual_num(res, "B_WT"), -0.0023355, tolerance = 2e-7)
  expect_equal(manual_num(res, "SE_WT"), 0.0005661, tolerance = 2e-7)
  expect_equal(manual_num(res, "B_CONS"), 8.275464, tolerance = 1e-4)
  expect_equal(manual_num(res, "SE_CONS"), 2.554142, tolerance = 2e-5)
  expect_manual_output_match(res, "E_B_ROWS=1\\s+E_B_COLS=3")
  expect_manual_output_match(res, "E_V_ROWS=3\\s+E_V_COLS=3")
})

test_that("ml: example 1 additional [R] Maximize stored results", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight)",
      "ml maximize",
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_OPT=" e(opt)',
      'display "E_WHICH=" e(which)',
      'display "E_DERIV_USEMINBOUND=" e(deriv_useminbound)',
      "capture noisily matrix list e(gradient)",
      'display "GRAD_RC=" _rc',
      "capture noisily matrix list e(ilog)",
      'display "ILOG_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald", info = res$output)
  expect_identical(manual_tag(res, "E_OPT"), "moptimize", info = res$output)
  expect_identical(manual_tag(res, "E_WHICH"), "max", info = res$output)
  expect_identical(manual_tag(res, "E_DERIV_USEMINBOUND"), "off", info = res$output)
  expect_identical(manual_tag(res, "GRAD_RC"), "0", info = res$output)
  expect_identical(manual_tag(res, "ILOG_RC"), "0", info = res$output)
})

test_that("ml: subcommands check, query, count, search, display, clear, and errors", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight)",
      "ml check",
      "ml query",
      "ml count clear",
      "ml search",
      "ml maximize",
      "ml display, level(90)",
      "ml clear",
      "capture noisily ml maximize",
      'display "NOMOD_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "-51\\.29289")
  expect_manual_output_match(res, "Method:\\s+lf")
  expect_manual_output_match(res, "Program:\\s+myprobit")
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|",
    c(-0.1039513, 0.051569, -2.02, 0.044, -0.1887748, -0.0191278),
    tol = c(2e-6, 2e-7, 0, 0, 2e-6, 2e-6),
    label = "mpg level(90)"
  )
  expect_identical(manual_tag(res, "NOMOD_RC"), "119", info = res$output)
})

test_that("ml: example 1 noninteractive maximize option and ml score", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight), maximize",
      'display "MAXOPT_LL=" %12.6f e(ll)',
      "capture noisily ml score sc1",
      'display "SCORE_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "MAXOPT_LL"), -26.844189, tolerance = 1e-6)
  expect_identical(manual_tag(res, "SCORE_RC"), "0", info = res$output)
})

test_that("ml: example 2 method lf two-equation two-depvar model with /s", {
  res <- run_manual_example(
    c(
      "program myweib",
      "    version 19",
      "    args lnf theta1 theta2",
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`theta2')",
      "    quietly generate double `M' = ($ML_y1*exp(-`theta1'))^`p'",
      "    quietly generate double `R' = ln($ML_y1)-`theta1'",
      "    quietly replace `lnf' = -`M' + $ML_y2*(`theta2'-`theta1' + (`p'-1)*`R')",
      "end",
      'use "cancer.dta", clear',
      "ml model lf myweib (studytime died = i.drug age) /s",
      "ml maximize",
      'display "E_N=" e(N)',
      'display "E_K_EQ=" e(k_eq)',
      'display "E_K_DV=" e(k_dv)',
      'display "E_DF_M=" e(df_m)',
      'display "E_LL=" %12.6f e(ll)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_METHOD=" e(ml_method)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  weib_check_output(res)
  expect_manual_row_approx(
    res, "^\\s*/s\\s*\\|",
    c(0.5573333, 0.1402154, 3.97, 0.000, 0.2825162, 0.8321504),
    tol = c(5e-6, 5e-6, 0.01, 0, 5e-6, 5e-6),
    label = "/s"
  )
  expect_equal(manual_num(res, "E_N"), 48)
  expect_equal(manual_num(res, "E_K_EQ"), 2)
  expect_equal(manual_num(res, "E_K_DV"), 2)
  expect_equal(manual_num(res, "E_DF_M"), 3)
  expect_equal(manual_num(res, "E_LL"), -110.26736, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_CHI2"), 35.25, tolerance = 0.02)
  expect_identical(manual_tag(res, "E_DEPVAR"), "studytime died")
  expect_identical(manual_tag(res, "E_METHOD"), "lf")
})

test_that("ml: example 2 method lf two-equation two-depvar model with ()", {
  res <- run_manual_example(
    c(
      "program myweib",
      "    version 19",
      "    args lnf theta1 theta2",
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`theta2')",
      "    quietly generate double `M' = ($ML_y1*exp(-`theta1'))^`p'",
      "    quietly generate double `R' = ln($ML_y1)-`theta1'",
      "    quietly replace `lnf' = -`M' + $ML_y2*(`theta2'-`theta1' + (`p'-1)*`R')",
      "end",
      'use "cancer.dta", clear',
      "ml model lf myweib (studytime died = i.drug age) ()",
      "ml maximize"
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  weib_check_output(res)
})

test_that("ml: example 3 method d0", {
  res <- run_manual_example(
    c(
      "program weib0",
      "    version 19",
      "    args todo b lnf",
      "    tempvar theta1 theta2",
      "    mleval `theta1' = `b', eq(1)",
      "    mleval `theta2' = `b', eq(2)",
      '    local t "$ML_y1"',
      '    local d "$ML_y2"',
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`theta2')",
      "    quietly generate double `M' = (`t'*exp(-`theta1'))^`p'",
      "    quietly generate double `R' = ln(`t')-`theta1'",
      "    mlsum `lnf' = -`M' + `d'*(`theta2'-`theta1' + (`p'-1)*`R')",
      "end",
      'use "cancer.dta", clear',
      "ml model d0 weib0 (studytime died = i.drug age) /s",
      "ml maximize",
      'display "E_METHOD=" e(ml_method)',
      'display "E_LL=" %12.6f e(ll)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  weib_check_output(res)
  expect_identical(manual_tag(res, "E_METHOD"), "d0")
  expect_equal(manual_num(res, "E_LL"), -110.26736, tolerance = 1e-5)
})

test_that("ml: example 4 method d1 and d1debug", {
  res <- run_manual_example(
    c(
      "program weib1",
      "    version 19",
      "    args todo b lnf g",
      "    tempvar t1 t2",
      "    mleval `t1' = `b', eq(1)",
      "    mleval `t2' = `b', eq(2)",
      '    local t "$ML_y1"',
      '    local d "$ML_y2"',
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`t2')",
      "    quietly generate double `M' = (`t'*exp(-`t1'))^`p'",
      "    quietly generate double `R' = ln(`t')-`t1'",
      "    mlsum `lnf' = -`M' + `d'*(`t2'-`t1' + (`p'-1)*`R')",
      "    if (`todo'==0 | `lnf'>=.) exit",
      "    tempname d1 d2",
      "    mlvecsum `lnf' `d1' = `p'*(`M'-`d'), eq(1)",
      "    mlvecsum `lnf' `d2' = `d' - `R'*`p'*(`M'-`d'), eq(2)",
      "    matrix `g' = (`d1',`d2')",
      "end",
      'use "cancer.dta", clear',
      "generate byte drug2 = (drug == 2) if !missing(drug)",
      "generate byte drug3 = (drug == 3) if !missing(drug)",
      "capture noisily ml model d1debug weib1 (studytime died = drug2 drug3 age) /s",
      'display "D1DBG_RC=" _rc',
      "ml model d1 weib1 (studytime died = drug2 drug3 age) /s",
      "ml maximize",
      'display "E_METHOD=" e(ml_method)',
      'display "E_LL=" %12.6f e(ll)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D1DBG_RC"), "0", info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-110\\.2673[56]")
  expect_identical(manual_tag(res, "E_METHOD"), "d1")
  expect_equal(manual_num(res, "E_LL"), -110.26736, tolerance = 1e-5)
})

test_that("ml: example 5 method d2 and d2debug", {
  res <- run_manual_example(
    c(
      "program weib2",
      "    version 19",
      "    args todo b lnf g H",
      "    tempvar t1 t2",
      "    mleval `t1' = `b', eq(1)",
      "    mleval `t2' = `b', eq(2)",
      '    local t "$ML_y1"',
      '    local d "$ML_y2"',
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`t2')",
      "    quietly generate double `M' = (`t'*exp(-`t1'))^`p'",
      "    quietly generate double `R' = ln(`t')-`t1'",
      "    mlsum `lnf' = -`M' + `d'*(`t2'-`t1' + (`p'-1)*`R')",
      "    if (`todo'==0 | `lnf'>=.) exit",
      "    tempname d1 d2",
      "    mlvecsum `lnf' `d1' = `p'*(`M'-`d'), eq(1)",
      "    mlvecsum `lnf' `d2' = `d' - `R'*`p'*(`M'-`d'), eq(2)",
      "    matrix `g' = (`d1',`d2')",
      "    if (`todo'==1 | `lnf'>=.) exit",
      "    tempname d11 d12 d22",
      "    mlmatsum `lnf' `d11' = -`p'^2 * `M', eq(1)",
      "    mlmatsum `lnf' `d12' = `p'*(`M'-`d' + `R'*`p'*`M'), eq(1,2)",
      "    mlmatsum `lnf' `d22' = -`p'*`R'*(`R'*`p'*`M' + `M' - `d'), eq(2)",
      "    matrix `H' = (`d11',`d12' \\ `d12'',`d22')",
      "end",
      'use "cancer.dta", clear',
      "generate byte drug2 = (drug == 2) if !missing(drug)",
      "generate byte drug3 = (drug == 3) if !missing(drug)",
      "capture noisily ml model d2debug weib2 (studytime died = drug2 drug3 age) /s",
      'display "D2DBG_RC=" _rc',
      "ml model d2 weib2 (studytime died = drug2 drug3 age) /s",
      "ml maximize",
      'display "E_METHOD=" e(ml_method)',
      'display "E_LL=" %12.6f e(ll)'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D2DBG_RC"), "0", info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-110\\.2673[56]")
  expect_identical(manual_tag(res, "E_METHOD"), "d2")
  expect_equal(manual_num(res, "E_LL"), -110.26736, tolerance = 1e-5)
})

test_that("ml: example 6 method lf1 with vce(robust)", {
  res <- run_manual_example(
    c(
      "program weib1",
      "    version 19",
      "    args todo b lnfj g1 g2",
      "    tempvar t1 t2",
      "    mleval `t1' = `b', eq(1)",
      "    mleval `t2' = `b', eq(2)",
      '    local t "$ML_y1"',
      '    local d "$ML_y2"',
      "    tempvar p M R",
      "    quietly generate double `p' = exp(`t2')",
      "    quietly generate double `M' = (`t'*exp(-`t1'))^`p'",
      "    quietly generate double `R' = ln(`t')-`t1'",
      "    quietly replace `lnfj' = -`M' + `d'*(`t2'-`t1' + (`p'-1)*`R')",
      "    if (`todo'==0) exit",
      "    quietly replace `g1' = `p'*(`M'-`d')",
      "    quietly replace `g2' = `d' - `R'*`p'*(`M'-`d')",
      "end",
      'use "cancer.dta", clear',
      "generate byte drug2 = (drug == 2) if !missing(drug)",
      "generate byte drug3 = (drug == 3) if !missing(drug)",
      "ml model lf1 weib1 (studytime died = drug2 drug3 age) /s, vce(robust)",
      "ml maximize",
      'display "E_VCE=" e(vce)',
      'display "E_VCETYPE=" e(vcetype)',
      'display "E_CRITTYPE=" e(crittype)',
      'display "E_LL=" %12.6f e(ll)',
      "capture noisily matrix list e(V_modelbased)",
      'display "VMB_RC=" _rc'
    ),
    data = c("cancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_VCE"), "robust")
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
  expect_equal(tolower(manual_tag(res, "E_CRITTYPE")), "log pseudolikelihood")
  expect_equal(manual_num(res, "E_LL"), -110.26736, tolerance = 1e-5)
  expect_identical(manual_tag(res, "VMB_RC"), "0", info = res$output)
})

test_that("ml: method lf vce(robust) stores V_modelbased, crittype, and robust SEs", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight), vce(robust)",
      "ml maximize",
      'display "E_VCE=" e(vce)',
      'display "E_VCETYPE=" e(vcetype)',
      'display "E_CRITTYPE=" e(crittype)',
      'display "SE_MPG=" %12.7f _se[mpg]',
      'display "SE_WT=" %12.7f _se[weight]',
      'display "SE_CONS=" %12.7f _se[_cons]',
      "capture noisily matrix list e(V_modelbased)",
      'display "VMB_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_VCE"), "robust")
  expect_identical(manual_tag(res, "E_VCETYPE"), "Robust")
  expect_equal(tolower(manual_tag(res, "E_CRITTYPE")), "log pseudolikelihood")
  expect_identical(manual_tag(res, "VMB_RC"), "0", info = res$output)
  # Robust SEs must not silently equal OIM SEs (0.0515689, 0.0005661, 2.554142).
  expect_true(abs(manual_num(res, "SE_MPG") - 0.0515689) > 1e-4, info = res$output)
})

test_that("ml: method lf2 evaluator (adapted from example 7)", {
  # Note: Example 7 in rml.pdf uses a symbolic survey dataset (q1, x1-x3, psuid, w, strid, sub).
  # This adapts mylf2probit verbatim to auto.dta to exercise lf2 and mlmatsum.
  res <- run_manual_example(
    c(
      "program mylf2probit",
      "    version 19",
      "    args todo b lnfj g1 H",
      "    tempvar z Fz lnf",
      "    mleval `z' = `b'",
      "    quietly generate double `Fz' = normal(`z') if $ML_y1 == 1",
      "    quietly replace `Fz' = normal(-`z') if $ML_y1 == 0",
      "    quietly replace `lnfj' = log(`Fz')",
      "    if (`todo'==0) exit",
      "    quietly replace `g1' = normalden(`z')/`Fz' if $ML_y1 == 1",
      "    quietly replace `g1' = -normalden(`z')/`Fz' if $ML_y1 == 0",
      "    if (`todo'==1) exit",
      "    mlmatsum `lnf' `H' = -`g1'*(`g1'+`z'), eq(1,1)",
      "end",
      'use "auto.dta", clear',
      "ml model lf2 mylf2probit (foreign = mpg weight)",
      "ml maximize",
      'display "E_METHOD=" e(ml_method)',
      'display "E_LL=" %12.6f e(ll)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_METHOD"), "lf2")
  expect_equal(manual_num(res, "E_LL"), -26.844189, tolerance = 1e-6)
})

test_that("ml: single-depvar method lf1 matches example 1 probit", {
  res <- run_manual_example(
    c(
      "program mylf1probit",
      "    version 19",
      "    args todo b lnfj g1",
      "    tempvar z Fz",
      "    mleval `z' = `b'",
      "    quietly generate double `Fz' = cond($ML_y1==1, normal(`z'), normal(-`z'))",
      "    quietly replace `lnfj' = ln(`Fz')",
      "    if (`todo'==0) exit",
      "    quietly replace `g1' = cond($ML_y1==1, normalden(`z')/`Fz', -normalden(`z')/`Fz')",
      "end",
      'use "auto.dta", clear',
      "ml model lf1 mylf1probit (foreign = mpg weight)",
      "ml maximize",
      'display "E_METHOD=" e(ml_method)',
      'display "E_LL=" %12.6f e(ll)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_METHOD"), "lf1")
  expect_equal(manual_num(res, "E_LL"), -26.844189, tolerance = 1e-6)
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|",
    c(-0.1039503, 0.0515689, -2.02, 0.044, -0.2050235, -0.0028772),
    tol = c(1e-6, 2e-7, 0, 0, 1e-6, 1e-6),
    label = "mpg lf1"
  )
})
