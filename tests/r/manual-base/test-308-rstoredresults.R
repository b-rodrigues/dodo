# Stata 19 Base Reference Manual — storedresults
# https://www.stata.com/manuals/rstoredresults.pdf
#
# Example 1 (pp. 2-3): describe + return list + return list, all
#   use "auto4.dta"
#   describe
#   return list
#   return list, all
#
# Example 2 (p. 3): using r() in expressions + replacement by next r-class cmd
#   summarize mpg
#   return list
#   generate double mpgstd = (mpg-r(mean))/r(sd)
#   summarize mpgstd
#
# Example 3 (p. 4): e-class results, ereturn list, e(sample)
#   regress mpg weight length
#   ereturn list
#   (also Option: ereturn list, all; sreturn list; sreturn list, all disallowed)
#
# Technical note (p. 5): accessing stored macros/matrices with single quotes
#   `e(depvar)' -> mpg, `e(b)' -> matrix

test_that("storedresults: manual example 1 describe and return list", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "describe",
      "return list"
    ),
    data = "auto4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # describe output (p. 2)
  expect_manual_output_match(res, "Observations:\\s+74\\s+1978 automobile data")
  expect_manual_output_match(res, "Variables:\\s+6")
  expect_manual_output_match(res, "^price\\s+int\\s+%8\\.0gc\\s+Price$")
  expect_manual_output_match(res, "^weight\\s+int\\s+%8\\.0gc\\s+Weight \\(lbs\\.\\)$")
  expect_manual_output_match(res, "^mpg\\s+byte\\s+%8\\.0g\\s+Mileage \\(mpg\\)$")
  expect_manual_output_match(res, "^make\\s+str17\\s+%-17s\\s+Make and model$")
  expect_manual_output_match(res, "^length\\s+int\\s+%8\\.0g\\s+Length \\(in\\.\\)$")
  expect_manual_output_match(res, "^rep78\\s+byte\\s+%8\\.0g\\s+Repair record 1978$")
  expect_manual_output_match(res, "^Sorted by:")

  # return list output (p. 2) — historical scalars must NOT appear without `, all`
  expect_manual_output_match(res, "scalars:")
  expect_manual_output_match(res, "r\\(changed\\)\\s*=\\s*0")
  expect_manual_output_match(res, "r\\(width\\)\\s*=\\s*25")
  expect_manual_output_match(res, "r\\(k\\)\\s*=\\s*6")
  expect_manual_output_match(res, "r\\(N\\)\\s*=\\s*74")
  expect_false(
    any(grepl("r\\(widthmax\\)", res$lines)),
    info = paste("Historical scalar r(widthmax) should not appear in plain `return list`:\n", res$output)
  )
  expect_manual_output_match(res, "macros:")
  expect_manual_output_match(res, "r\\(datalabel\\)\\s*:\\s*\"1978 automobile data\"")
})

test_that("storedresults: manual example 1 return list, all shows historical results", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "describe",
      "return list, all"
    ),
    data = "auto4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(changed\\)\\s*=\\s*0")
  expect_manual_output_match(res, "r\\(width\\)\\s*=\\s*25")
  expect_manual_output_match(res, "r\\(k\\)\\s*=\\s*6")
  expect_manual_output_match(res, "r\\(N\\)\\s*=\\s*74")
  expect_manual_output_match(res, "r\\(datalabel\\)\\s*:\\s*\"1978 automobile data\"")
  expect_manual_output_match(res, "Historical")
  expect_manual_output_match(res, "r\\(widthmax\\)\\s*=\\s*1048576")
  expect_manual_output_match(res, "r\\(k_max\\)\\s*=\\s*5000")
  expect_manual_output_match(res, "r\\(N_max\\)\\s*=\\s*2147483619")
})

test_that("storedresults: manual example 2 summarize r() in expressions", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "summarize mpg",
      "return list",
      "generate double mpgstd = (mpg-r(mean))/r(sd)",
      "summarize mpgstd",
      'display "AFTER_MEAN=" %20.6e r(mean)',
      'display "AFTER_SD=" %15.12f r(sd)'
    ),
    data = "auto4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # summarize mpg table (p. 3)
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(74, 21.2973, 5.785503, 12, 41), tol = c(0, 5e-5, 5e-7, 0, 0), label = "summarize mpg")

  # return list scalars after summarize mpg (p. 3)
  expect_manual_output_match(res, "scalars:")
  expect_manual_output_match(res, "r\\(N\\)\\s*=\\s*74")
  expect_manual_output_match(res, "r\\(sum_w\\)\\s*=\\s*74")
  expect_manual_row_approx(res, "r\\(mean\\)\\s*=", c(21.2972972972973), tol = 1e-12, label = "r(mean)")
  expect_manual_row_approx(res, "r\\(Var\\)\\s*=", c(33.47204738985561), tol = 1e-12, label = "r(Var)")
  expect_manual_row_approx(res, "r\\(sd\\)\\s*=", c(5.785503209735141), tol = 1e-12, label = "r(sd)")
  expect_manual_output_match(res, "r\\(min\\)\\s*=\\s*12")
  expect_manual_output_match(res, "r\\(max\\)\\s*=\\s*41")
  expect_manual_output_match(res, "r\\(sum\\)\\s*=\\s*1576")

  # summarize mpgstd table (p. 3) — standardized mean is ~0 (machine epsilon)
  expect_manual_row_approx(res, "^\\s*mpgstd\\s+", c(74, 0, 1, -1.606999, 3.40553), tol = c(0, 1e-14, 1e-12, 5e-7, 5e-6), label = "summarize mpgstd")

  # r(mean) replaced by summarize mpgstd (p. 3)
  expect_equal(manual_num(res, "AFTER_MEAN"), 0, tolerance = 1e-14)
  expect_equal(manual_num(res, "AFTER_SD"), 1, tolerance = 1e-12)
})

test_that("storedresults: manual example 3 regress ereturn list and e(sample)", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "regress mpg weight length",
      "ereturn list",
      "count if e(sample)",
      "display \"DEP_Q=`e(depvar)'\"",
      "display \"MAT_Q=`e(b)'\"",
      'display "E_B_DIM=" rowsof(e(b)) "x" colsof(e(b))',
      'display "E_V_DIM=" rowsof(e(V)) "x" colsof(e(V))',
      'display "E_BETA_DIM=" rowsof(e(beta)) "x" colsof(e(beta))'
    ),
    data = "auto4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # ereturn list scalars (p. 4)
  expect_manual_output_match(res, "scalars:")
  expect_manual_output_match(res, "e\\(N\\)\\s*=\\s*74")
  expect_manual_output_match(res, "e\\(sum_w\\)\\s*=\\s*74")
  expect_manual_output_match(res, "e\\(df_m\\)\\s*=\\s*2")
  expect_manual_output_match(res, "e\\(df_r\\)\\s*=\\s*71")
  expect_manual_row_approx(res, "e\\(F\\)\\s*=", c(69.34050004300227), tol = 1e-10, label = "e(F)")
  expect_manual_row_approx(res, "e\\(r2\\)\\s*=", c(0.6613903979336323), tol = 1e-12, label = "e(r2)")
  expect_manual_row_approx(res, "e\\(rmse\\)\\s*=", c(3.413681741382589), tol = 1e-12, label = "e(rmse)")
  expect_manual_row_approx(res, "e\\(mss\\)\\s*=", c(1616.08062422659), tol = 1e-10, label = "e(mss)")
  expect_manual_row_approx(res, "e\\(rss\\)\\s*=", c(827.3788352328695), tol = 1e-10, label = "e(rss)")
  expect_manual_row_approx(res, "e\\(r2_a\\)\\s*=", c(0.6518520992838754), tol = 1e-12, label = "e(r2_a)")
  expect_manual_row_approx(res, "e\\(ll\\)\\s*=", c(-194.3267619410807), tol = 1e-10, label = "e(ll)")
  expect_manual_row_approx(res, "e\\(ll_0\\)\\s*=", c(-234.3943376482347), tol = 1e-10, label = "e(ll_0)")
  expect_manual_output_match(res, "e\\(rank\\)\\s*=\\s*3")

  # ereturn list macros (p. 4)
  expect_manual_output_match(res, "macros:")
  expect_manual_output_match(res, "e\\(cmdline\\)\\s*:\\s*\"regress mpg weight length\"")
  expect_manual_output_match(res, "e\\(title\\)\\s*:\\s*\"Linear regression\"")
  expect_manual_output_match(res, "e\\(marginsok\\)\\s*:\\s*\"XB default\"")
  expect_manual_output_match(res, "e\\(vce\\)\\s*:\\s*\"ols\"")
  expect_manual_output_match(res, "e\\(depvar\\)\\s*:\\s*\"mpg\"")
  expect_manual_output_match(res, "e\\(cmd\\)\\s*:\\s*\"regress\"")
  expect_manual_output_match(res, "e\\(properties\\)\\s*:\\s*\"b V\"")
  expect_manual_output_match(res, "e\\(predict\\)\\s*:\\s*\"regres_p\"")
  expect_manual_output_match(res, "e\\(model\\)\\s*:\\s*\"ols\"")
  expect_manual_output_match(res, "e\\(estat_cmd\\)\\s*:\\s*\"regress_estat\"")

  # ereturn list matrices and functions (p. 4)
  expect_manual_output_match(res, "matrices:")
  expect_manual_output_match(res, "e\\(b\\)\\s*:\\s*1 x 3")
  expect_manual_output_match(res, "e\\(V\\)\\s*:\\s*3 x 3")
  expect_manual_output_match(res, "e\\(beta\\)\\s*:\\s*1 x 2")
  expect_manual_output_match(res, "functions:")
  expect_manual_output_match(res, "e\\(sample\\)")

  # e(sample) evaluates to 1 for all 74 observations
  expect_manual_output_match(res, "^\\s*74\\s*$")

  # Technical note (p. 5): quoted macro and matrix expansion
  expect_identical(manual_tag(res, "DEP_Q"), "mpg")
  expect_identical(manual_tag(res, "MAT_Q"), "matrix")
  expect_identical(manual_tag(res, "E_B_DIM"), "1x3")
  expect_identical(manual_tag(res, "E_V_DIM"), "3x3")
  expect_identical(manual_tag(res, "E_BETA_DIM"), "1x2")
})

test_that("storedresults: ereturn list, all and sreturn list option rules", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "regress mpg weight length",
      "ereturn list, all",
      "sreturn list",
      "capture sreturn list, all",
      'display "SRET_ALL_RC=" _rc'
    ),
    data = "auto4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "e\\(N\\)\\s*=\\s*74")
  # Manual p. 1: "all is not allowed with sreturn list because s() does not allow
  # hidden or historical results."
  expect_gt(manual_num(res, "SRET_ALL_RC"), 0)
})
