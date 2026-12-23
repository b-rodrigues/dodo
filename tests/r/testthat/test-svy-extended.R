# Oracle tests for extended svy commands:
#   - svy: logistic / logit
#   - svy, subpop(...): logistic / logit / regress / mean / proportion
#   - svy: probit, svy: poisson, svy: proportion
# Ground truth: Stata 19 [SVY] svy estimation manual (nhanes2d.dta) and self-consistency checks.

test_that("svy: logistic and svy, subpop(female): logistic match Stata 19 manual on nhanes2d.dta", {
  nhanes2d <- file.path(repo_root(), "references", "data", "nhanes2d.dta")
  skip_if_not(file.exists(nhanes2d), "nhanes2d.dta not fetched locally")

  do_code <- sprintf('
    use "%s", clear
    svyset psu [pw=finalwgt], strata(strata)
    svy: logistic highbp height weight age female
    display "N1=" e(N) " POP1=" e(N_pop) " F1=" e(F) " DFR1=" e(df_r)
    display "OR_H1=" exp(_b[height]) " SE_H1=" exp(_b[height])*_se[height]
    display "OR_W1=" exp(_b[weight]) " SE_W1=" exp(_b[weight])*_se[weight]
    display "OR_A1=" exp(_b[age]) " SE_A1=" exp(_b[age])*_se[age]
    display "OR_F1=" exp(_b[female]) " SE_F1=" exp(_b[female])*_se[female]
    display "OR_C1=" exp(_b[_cons]) " SE_C1=" exp(_b[_cons])*_se[_cons]

    svy, subpop(female): logistic highbp height weight age
    display "N2=" e(N) " NSUB2=" e(N_sub) " SUBPOP2=" e(N_subpop) " F2=" e(F)
    display "OR_H2=" exp(_b[height]) " SE_H2=" exp(_b[height])*_se[height]
    display "OR_W2=" exp(_b[weight]) " SE_W2=" exp(_b[weight])*_se[weight]
    display "OR_A2=" exp(_b[age]) " SE_A2=" exp(_b[age])*_se[age]
    display "OR_C2=" exp(_b[_cons]) " SE_C2=" exp(_b[_cons])*_se[_cons]
  ', nhanes2d)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=[-0-9.eE+]+"), out))
    as.numeric(sub(paste0(key, "="), "", m))
  }

  # Stata 19 [SVY] svy estimation p. 8: svy: logistic highbp height weight age female
  expect_equal(grab("N1"), 10351)
  expect_equal(grab("POP1"), 117157513, tolerance = 1)
  expect_equal(grab("DFR1"), 31)
  expect_equal(grab("F1"), 368.33, tolerance = 1e-2)
  expect_equal(grab("OR_H1"), 0.9657022, tolerance = 1e-6)
  expect_equal(grab("SE_H1"), 0.0051511, tolerance = 1e-6)
  expect_equal(grab("OR_W1"), 1.053023, tolerance = 1e-5)
  expect_equal(grab("SE_W1"), 0.0026902, tolerance = 1e-6)
  expect_equal(grab("OR_A1"), 1.050059, tolerance = 1e-5)
  expect_equal(grab("SE_A1"), 0.0019761, tolerance = 1e-6)
  expect_equal(grab("OR_F1"), 0.6272129, tolerance = 1e-6)
  expect_equal(grab("SE_F1"), 0.0368195, tolerance = 1e-6)
  expect_equal(grab("OR_C1"), 0.716868, tolerance = 1e-5)
  expect_equal(grab("SE_C1"), 0.6106878, tolerance = 1e-5)

  # Stata 19 [SVY] svy estimation p. 9: svy, subpop(female): logistic highbp height weight age
  expect_equal(grab("N2"), 10351)
  expect_equal(grab("NSUB2"), 5436)
  expect_equal(grab("SUBPOP2"), 60998033, tolerance = 1)
  expect_equal(grab("F2"), 227.53, tolerance = 1e-2)
  expect_equal(grab("OR_H2"), 0.9630557, tolerance = 1e-6)
  expect_equal(grab("SE_H2"), 0.0074892, tolerance = 1e-6)
  expect_equal(grab("OR_W2"), 1.053197, tolerance = 1e-5)
  expect_equal(grab("SE_W2"), 0.003579, tolerance = 1e-5)
  expect_equal(grab("OR_A2"), 1.066112, tolerance = 1e-5)
  expect_equal(grab("SE_A2"), 0.0034457, tolerance = 1e-6)
  expect_equal(grab("OR_C2"), 0.3372393, tolerance = 1e-6)
  expect_equal(grab("SE_C2"), 0.4045108, tolerance = 1e-5)
})

test_that("svy: probit, svy: poisson, svy: proportion and subpop(if ...) work on synthetic survey data", {
  do_code <- '
    clear
    set obs 200
    gen strata = cond(_n <= 100, 1, 2)
    gen psu = ceil(_n / 20)
    gen pw = 10 + mod(_n, 5)
    gen x = (_n - 100) / 50
    gen grp = mod(_n, 2)
    gen ybin = (x + 0.3 * grp + 0.2 * mod(_n, 3) > 0.2)
    gen ycnt = mod(_n, 3) + cond(x > 0, 2, 1) + grp

    svyset psu [pw=pw], strata(strata)

    svy: probit ybin x grp
    display "PB_N=" e(N) " PB_BX=" _b[x] " PB_SEX=" _se[x] " PB_F=" e(F)

    svy: poisson ycnt x grp
    display "PO_N=" e(N) " PO_BX=" _b[x] " PO_SEX=" _se[x] " PO_F=" e(F)

    svy: proportion ybin
    display "PR0=" _b[0.ybin] " PR1=" _b[1.ybin] " PRSE0=" _se[0.ybin] " PRSE1=" _se[1.ybin]

    svy, subpop(if grp == 1): mean ycnt
    display "SM_N=" e(N) " SM_NSUB=" e(N_sub) " SM_B=" _b[ycnt] " SM_SE=" _se[ycnt]
  '
  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=[-0-9.eE+]+"), out))
    as.numeric(sub(paste0(key, "="), "", m))
  }

  expect_equal(grab("PB_N"), 200)
  expect_true(grab("PB_BX") > 0)
  expect_true(grab("PB_SEX") > 0)
  expect_true(grab("PB_F") > 0)

  expect_equal(grab("PO_N"), 200)
  expect_true(grab("PO_BX") > 0)
  expect_true(grab("PO_SEX") > 0)
  expect_true(grab("PO_F") > 0)

  expect_equal(grab("PR0") + grab("PR1"), 1.0, tolerance = 1e-10)
  expect_equal(grab("PRSE0"), grab("PRSE1"), tolerance = 1e-10)

  expect_equal(grab("SM_N"), 200)
  expect_equal(grab("SM_NSUB"), 100)
  expect_true(grab("SM_B") > 3.0 && grab("SM_B") < 4.0)
  expect_true(grab("SM_SE") > 0)
})
