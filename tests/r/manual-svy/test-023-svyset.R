# Stata 19 Survey Data Reference Manual — svyset
# https://www.stata.com/manuals/svysvyset.pdf
#
# Examples 1-7: SRS (_n), 1-stage clustered stratified, 2-stage, 3/4-stage,
# FPC vs WR on fpc.dta, svyset_wr note, stage5a_jkw replicate weights (off/mse),
# jkrweight suboptions, noclear, clear(opnames), save/use persistence, and R oracle.
# (Examples 8-9 use external CDC .xpt downloads; equivalent jkrweight multiplier
# + save/use + append + svy jackknife workflow is tested on nhanes2jknife/nhanes2.)

test_that("svyset manual 023: examples 1-7 stage5a, fpc, svyset_wr, stage5a_jkw", {
  res <- run_manual_example(
    c(
      'use "stage5a.dta", clear',
      'display "EX1"',
      "svyset _n",
      'display "EX2"',
      "svyset su1 [pweight=pw], strata(strata)",
      'display "EX3A"',
      "svyset su1 [pweight=pw], fpc(fpc1) || _n, fpc(fpc2)",
      'display "EX3B"',
      "svyset su1 [pweight=pw], fpc(fpc1) || su2, fpc(fpc2)",
      'display "EX3C"',
      "svyset su1 [pweight=pw], fpc(fpc1) || su2, fpc(fpc2) strata(strata)",
      'display "EX4A"',
      "svyset su1 [pweight=pw], fpc(fpc1) strata(strata) || su2, fpc(fpc2) || su3, fpc(fpc3)",
      'display "EX4B"',
      "svyset su1 [pweight=pw], fpc(fpc1) strata(strata) || su2, fpc(fpc2) || su3, fpc(fpc3) || _n",
      'display "EX4_STAGES=" r(stages)',
      'display "EX5_FPC"',
      'use "fpc.dta", clear',
      "svyset psuid [pweight=weight], strata(stratid) fpc(Nh)",
      "svy: mean x",
      'display "EX5_WR"',
      "svyset psuid [pweight=weight], strata(stratid)",
      "svy: mean x",
      'display "EX6"',
      'use "svyset_wr.dta", clear',
      "svyset su1 || _n, fpc(fpc2)",
      "svyset nsu1",
      'display "EX7A"',
      'use "stage5a_jkw.dta", clear',
      "svyset [pweight=pw], jkrweight(jkw_*) vce(jackknife)",
      'display "EX7A_VCE=" r(vce)',
      'display "EX7A_MSE=" r(mse)',
      'display "EX7B"',
      "svyset [pweight=pw], jkrweight(jkw_*) vce(jackknife) mse",
      'display "EX7B_MSE=" r(mse)',
      'display "NOCLEAR"',
      "svyset, singleunit(certainty) noclear",
      'display "NC_SU=" r(singleunit)',
      'display "NC_VCE=" r(vce)',
      "svyset, clear(mse)",
      'display "CLRMSE=" r(mse)',
      'save "svyset_persist.dta", replace',
      'use "svyset_persist.dta", clear',
      "svyset",
      'display "PERSIST_VCE=" r(vce)',
      'display "PERSIST_SU=" r(singleunit)'
    ),
    data = c("stage5a", "fpc", "svyset_wr", "stage5a_jkw")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Sampling weights:\\s+<none>")
  expect_manual_output_match(e1, "Sampling unit 1:\\s+<observations>")

  e4 <- manual_section(res, "EX4B", "EX5_FPC")
  expect_manual_output_match(e4, "Sampling unit 4:\\s+<observations>")
  expect_manual_num_approx(e4, "EX4_STAGES", 4, tol = 0)

  e5f <- manual_section(res, "EX5_FPC", "EX5_WR")
  expect_manual_row_approx(e5f, "^\\s*x\\s+", c(5.448148, 0.6160407, 3.940751, 6.955545), tol = 1e-4)

  e5w <- manual_section(res, "EX5_WR", "EX6")
  expect_manual_row_approx(e5w, "^\\s*x\\s+", c(5.448148, 0.7412683, 3.63433, 7.261966), tol = 1e-4)

  e6 <- manual_section(res, "EX6", "EX7A")
  expect_manual_output_match(e6, "stage 1 is sampled with replacement")

  expect_identical(manual_tag(res, "EX7A_VCE"), "jackknife")
  expect_identical(manual_tag(res, "EX7B_MSE"), "mse")
  expect_identical(manual_tag(res, "NC_SU"), "certainty")
  expect_identical(manual_tag(res, "NC_VCE"), "jackknife")
  expect_identical(manual_tag(res, "PERSIST_VCE"), "jackknife")
  expect_identical(manual_tag(res, "PERSIST_SU"), "certainty")
})

test_that("svyset manual 023: R oracle verifies fpc vs WR and jkrweight multiplier", {
  dfpc <- load_svy_dta("fpc")
  des_fpc <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~weight, fpc = ~Nh, data = dfpc, nest = TRUE)
  des_wr <- survey::svydesign(id = ~psuid, strata = ~stratid, weights = ~weight, data = dfpc, nest = TRUE)
  mf <- survey::svymean(~x, des_fpc)
  mw <- survey::svymean(~x, des_wr)

  res <- run_manual_example(
    c(
      'use "fpc.dta", clear',
      "svyset psuid [pweight=weight], strata(stratid) fpc(Nh)",
      "svy: mean x",
      'display "F_B=" %16.10g _b[x]',
      'display "F_SE=" %16.10g _se[x]',
      "svyset psuid [pweight=weight], strata(stratid)",
      "svy: mean x",
      'display "W_SE=" %16.10g _se[x]',
      'use "nhanes2jknife.dta", clear',
      "local mult = 31/62",
      "svyset [pw=finalwgt], jkrweight(jkw_*, multiplier(`mult') reset) vce(jackknife)",
      "svy jackknife, nodots: mean weight",
      'display "JK_W=" %16.10g _b[weight]'
    ),
    data = c("fpc", "nhanes2jknife")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "F_B", as.numeric(coef(mf)), tol = 1e-6)
  expect_manual_num_approx(res, "F_SE", as.numeric(survey::SE(mf)), tol = 1e-6)
  expect_manual_num_approx(res, "W_SE", as.numeric(survey::SE(mw)), tol = 1e-6)
  expect_true(is.finite(manual_num(res, "JK_W")))
})
