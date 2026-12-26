# Stata 19 Base Reference Manual — mlogit postestimation
# https://www.stata.com/manuals/rmlogitpostestimation.pdf
#
# Covers Remarks and examples on sysdsn1.dta:
#   - Example 1: predicted probabilities via predict outcome(1) / outcome(Prepaid)
#     with if e(sample), summarize output and r() stored results, and mlogit e().
#   - Example 2: linear predictions (xb) for Indemnity, Prepaid, Uninsure, stdp,
#     stddp with outcome(Prepaid,Uninsure), and list in 1/5.
#   - Example 3: predictive margins (recycled predictions by hand) and margins
#     nonwhite, predict(outcome(...)) noesample.
#   - Technical note: classification table using predict ..., index and stddp.
#   - Example 4: average marginal effects via margins, dydx(*) predict(outcome(Indemnity)).
#   - Example 5: Wald tests via test (across equations, [Uninsure], [3],
#     [Prepaid]: ..., [Prepaid=Uninsure], [Prepaid=Uninsure]: ..., linear expr),
#     plus r(chi2), r(df), r(p).

test_that("mlogitpostestimation: example 1 predicted probabilities and stored results", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age i.male i.nonwhite i.site",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_K_OUT=" e(k_out)',
      'display "E_BASEOUT=" e(baseout)',
      "predict p1 if e(sample), outcome(1)",
      "summarize p1",
      'display "P1_N=" r(N)',
      'display "P1_MEAN=" %12.8f r(mean)',
      'display "P1_SD=" %12.8f r(sd)',
      'display "P1_MIN=" %12.8f r(min)',
      'display "P1_MAX=" %12.8f r(max)',
      "predict p2 if e(sample), outcome(Prepaid)",
      "summarize p2",
      'display "P2_N=" r(N)',
      'display "P2_MEAN=" %12.8f r(mean)',
      'display "P2_SD=" %12.8f r(sd)',
      'display "P2_MIN=" %12.8f r(min)',
      'display "P2_MAX=" %12.8f r(max)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "E_CMD"), "mlogit")
  expect_equal(manual_num(res, "E_N"), 615)
  expect_equal(manual_num(res, "E_K_OUT"), 3)
  expect_equal(manual_num(res, "E_BASEOUT"), 1)
  expect_manual_output_match(res, "\\(29 missing values generated\\)")
  expect_manual_row_approx(
    res, "^\\s*p1\\s+",
    c(615, 0.4764228, 0.1032279, 0.1698142, 0.71939),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "summarize p1"
  )
  expect_manual_row_approx(
    res, "^\\s*p2\\s+",
    c(615, 0.4504065, 0.1125962, 0.1964103, 0.7885724),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "summarize p2"
  )
  expect_equal(manual_num(res, "P1_N"), 615)
  expect_equal(manual_num(res, "P1_MEAN"), 0.4764228, tolerance = 1e-6)
  expect_equal(manual_num(res, "P1_SD"), 0.1032279, tolerance = 1e-6)
  expect_equal(manual_num(res, "P1_MIN"), 0.1698142, tolerance = 1e-6)
  expect_equal(manual_num(res, "P1_MAX"), 0.71939, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_N"), 615)
  expect_equal(manual_num(res, "P2_MEAN"), 0.4504065, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_SD"), 0.1125962, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_MIN"), 0.1964103, tolerance = 1e-6)
  expect_equal(manual_num(res, "P2_MAX"), 0.7885724, tolerance = 1e-6)
})

test_that("mlogitpostestimation: example 2 xb and stdp index values", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "predict p2 if e(sample), outcome(Prepaid)",
      "predict idx1, outcome(Indemnity) xb",
      "summarize idx1",
      "predict idx2, outcome(Prepaid) xb",
      "predict idx3, outcome(Uninsure) xb",
      "summarize idx2 idx3",
      "predict se2, outcome(Prepaid) stdp",
      "list p2 idx2 se2 in 1/5"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*idx1\\s+",
    c(643, 0, 0, 0, 0),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "idx1 (base outcome)"
  )
  expect_manual_row_approx(
    res, "^\\s*idx2\\s+",
    c(643, -0.0566113, 0.4962973, -1.298198, 1.700719),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "idx2 (Prepaid)"
  )
  expect_manual_row_approx(
    res, "^\\s*idx3\\s+",
    c(643, -1.980747, 0.6018139, -3.112741, -0.8258458),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6),
    label = "idx3 (Uninsure)"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.\\s+",
    c(0.3709022, -0.4831167, 0.2437772),
    tol = 1e-6, label = "list row 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\.\\s+",
    c(0.4977667, 0.055111, 0.1694686),
    tol = 1e-6, label = "list row 2"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\.\\s+",
    c(0.4113073, -0.1712106, 0.1793498),
    tol = 1e-6, label = "list row 3"
  )
  expect_manual_row_approx(
    res, "^\\s*4\\.\\s+",
    c(0.5424927, 0.3788345, 0.2513701),
    tol = 1e-6, label = "list row 4"
  )
  expect_manual_row_approx(
    res, "^\\s*5\\.\\s+\\.\\s+",
    c(-0.0925817, 0.1452616),
    tol = 1e-6, label = "list row 5"
  )
})

test_that("mlogitpostestimation: example 2 stddp outcome(Prepaid,Uninsure)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "predict idx2, outcome(Prepaid) xb",
      "predict idx3, outcome(Uninsure) xb",
      "predict se_2_3, outcome(Prepaid,Uninsure) stddp",
      "list idx2 idx3 se_2_3 in 1/5"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*1\\.\\s+",
    c(-0.4831167, -3.073253, 0.5469354),
    tol = 1e-6, label = "stddp row 1"
  )
  expect_manual_row_approx(
    res, "^\\s*2\\.\\s+",
    c(0.055111, -2.715986, 0.4331918),
    tol = 1e-6, label = "stddp row 2"
  )
  expect_manual_row_approx(
    res, "^\\s*3\\.\\s+",
    c(-0.1712106, -1.579621, 0.3053815),
    tol = 1e-6, label = "stddp row 3"
  )
  expect_manual_row_approx(
    res, "^\\s*4\\.\\s+",
    c(0.3788345, -1.462007, 0.4492552),
    tol = 1e-6, label = "stddp row 4"
  )
  expect_manual_row_approx(
    res, "^\\s*5\\.\\s+",
    c(-0.0925817, -2.814022, 0.4024784),
    tol = 1e-6, label = "stddp row 5"
  )
})

test_that("mlogitpostestimation: example 2 predict outcome(#1) syntax", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "predict p1, outcome(#1)",
      "summarize p1"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p1\\s+643\\s+")
})

test_that("mlogitpostestimation: example 3 manual predictive margins (recycled predictions)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "gen byte nonwhold=nonwhite                    // save real race",
      "replace nonwhite=0                            // make everyone white",
      "predict wpind, outcome(Indemnity)       // predict probabilities",
      "predict wpp, outcome(Prepaid)",
      "predict wpnoi, outcome(Uninsure)",
      "replace nonwhite=1                            // make everyone nonwhite",
      "predict nwpind, outcome(Indemnity)",
      "predict nwpp, outcome(Prepaid)",
      "predict nwpnoi, outcome(Uninsure)",
      "replace nonwhite=nonwhold                   // restore real race",
      "summarize wp* nwp*, sep(3)"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(
    res, "^\\s*wpind\\s+",
    c(643, 0.5141673, 0.0872679, 0.3092903, 0.71939),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "wpind"
  )
  expect_manual_row_approx(
    res, "^\\s*wpp\\s+",
    c(643, 0.4082052, 0.0993286, 0.1964103, 0.6502247),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "wpp"
  )
  expect_manual_row_approx(
    res, "^\\s*wpnoi\\s+",
    c(643, 0.0776275, 0.0360283, 0.0273596, 0.1302816),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "wpnoi"
  )
  expect_manual_row_approx(
    res, "^\\s*nwpind\\s+",
    c(643, 0.3112809, 0.0817693, 0.1511329, 0.535021),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "nwpind"
  )
  expect_manual_row_approx(
    res, "^\\s*nwpp\\s+",
    c(643, 0.630078, 0.0979976, 0.3871782, 0.8278881),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "nwpp"
  )
  expect_manual_row_approx(
    res, "^\\s*nwpnoi\\s+",
    c(643, 0.0586411, 0.0287185, 0.0209648, 0.0933874),
    tol = c(0, 1e-6, 1e-6, 1e-6, 1e-6), label = "nwpnoi"
  )
})

test_that("mlogitpostestimation: example 3 margins predictive margins with noesample", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "margins nonwhite, predict(outcome(Indemnity)) noesample",
      'display "R_N=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*643")
  expect_equal(manual_num(res, "R_N"), 643)
  expect_manual_row_approx(
    res, "^\\s*0\\s+",
    c(0.5141673, 0.0223485, 23.01, 0.000, 0.470365, 0.5579695),
    tol = c(1e-6, 1e-6, 0.01, 0, 1e-6, 1e-6),
    label = "nonwhite=0"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+",
    c(0.3112809, 0.0418049, 7.45, 0.000, 0.2293448, 0.393217),
    tol = c(1e-6, 1e-6, 0.01, 0, 1e-6, 1e-6),
    label = "nonwhite=1"
  )
})

test_that("mlogitpostestimation: example 3 marginsplot and remaining outcomes noesample", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "margins nonwhite, predict(outcome(Indemnity)) noesample",
      "marginsplot",
      "margins nonwhite, predict(outcome(Prepaid)) noesample",
      'display "PRE_N=" r(N)',
      "margins nonwhite, predict(outcome(Uninsure)) noesample",
      'display "UNI_N=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "PRE_N"), 643)
  expect_equal(manual_num(res, "UNI_N"), 643)
  expect_manual_output_match(res, "Pr\\(insure==Prepaid\\)")
  expect_manual_output_match(res, "Pr\\(insure==Uninsure\\)")
  expect_manual_row_approx(
    res, "^\\s*0\\s+(?=0?\\.4082)",
    c(0.4082052),
    tol = c(1e-6),
    label = "Prepaid nonwhite=0"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+(?=0?\\.6300)",
    c(0.630078),
    tol = c(1e-6),
    label = "Prepaid nonwhite=1"
  )
  expect_manual_row_approx(
    res, "^\\s*0\\s+(?=0?\\.0776)",
    c(0.0776275),
    tol = c(1e-6),
    label = "Uninsure nonwhite=0"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\s+(?=0?\\.0586)",
    c(0.0586411),
    tol = c(1e-6),
    label = "Uninsure nonwhite=1"
  )
})

test_that("mlogitpostestimation: example 3 margins nonwhite, noesample all outcomes", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "margins nonwhite, noesample",
      'display "ALL_N=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ALL_N"), 643)
  expect_manual_output_match(res, "Pr\\(insure==Indemnity\\)")
  expect_manual_output_match(res, "Pr\\(insure==Prepaid\\)")
  expect_manual_output_match(res, "Pr\\(insure==Uninsure\\)")
})

test_that("mlogitpostestimation: technical note classification table", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "predict indem, outcome(Indemnity) index                                       // obtain indexes",
      "predict prepaid, outcome(Prepaid) index",
      "gen diff = prepaid-indem                                                      // obtain difference",
      "predict sediff, outcome(Indemnity,Prepaid) stddp                              // & its standard error",
      "gen type = 1 if diff/sediff < -1.96                                           // definitely indemnity",
      "replace type = 3 if diff/sediff > 1.96                                        // definitely prepaid",
      "replace type = 2 if type>=. & diff/sediff < .               // ambiguous",
      'label def type 1 "Def Ind" 2 "Ambiguous" 3 "Def Prep"',
      "label values type type                                      // label results",
      "tabulate insure type",
      'display "TAB_N=" r(N)',
      'display "TAB_R=" r(r)',
      'display "TAB_C=" r(c)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Indemnity\\s*\\|?", c(78, 183, 33, 294), tol = 0, label = "Indemnity")
  expect_manual_row_approx(res, "^\\s*Prepaid\\s*\\|?", c(44, 177, 56, 277), tol = 0, label = "Prepaid")
  expect_manual_row_approx(res, "^\\s*Uninsure\\s*\\|?", c(12, 28, 5, 45), tol = 0, label = "Uninsure")
  expect_manual_row_approx(res, "^\\s*Total\\s*\\|?", c(134, 388, 94, 616), tol = 0, label = "Total")
  expect_equal(manual_num(res, "TAB_N"), 616)
})

test_that("mlogitpostestimation: example 4 average marginal effects dydx(*)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "margins, dydx(*) predict(outcome(Indemnity))",
      'display "R_N=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*615")
  expect_manual_output_match(res, "Pr\\(insure==Indemnity\\)")
  expect_equal(manual_num(res, "R_N"), 615)
  expect_manual_row_approx(
    res, "^\\s*age\\s+",
    c(0.0026655, 0.001399, 1.91, 0.057, -0.0000765, 0.0054074),
    tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6),
    label = "age"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.male\\s+",
    c(-0.1295734, 0.0450945, -2.87, 0.004, -0.2179571, -0.0411898),
    tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6),
    label = "1.male"
  )
  expect_manual_row_approx(
    res, "^\\s*1\\.nonwhite\\s+",
    c(-0.2032404, 0.0482554, -4.21, 0.000, -0.2978192, -0.1086616),
    tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6),
    label = "1.nonwhite"
  )
  expect_manual_row_approx(
    res, "^\\s*2(?:\\.site)?\\s+",
    c(0.0070995, 0.0479993, 0.15, 0.882, -0.0869775, 0.1011765),
    tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6),
    label = "2.site"
  )
  expect_manual_row_approx(
    res, "^\\s*3(?:\\.site)?\\s+",
    c(0.1216165, 0.0505833, 2.40, 0.016, 0.022475, 0.220758),
    tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6),
    label = "3.site"
  )
})

test_that("mlogitpostestimation: example 4 average marginal effects dydx(*) all outcomes", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "margins, dydx(*)",
      'display "R_N=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s*=\\s*615")
  expect_equal(manual_num(res, "R_N"), 615)
  expect_manual_output_match(res, "Pr\\(insure==Indemnity\\)")
  expect_manual_output_match(res, "Pr\\(insure==Prepaid\\)")
  expect_manual_output_match(res, "Pr\\(insure==Uninsure\\)")
})

test_that("mlogitpostestimation: example 5 test hypotheses about coefficients", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "test 2.site 3.site",
      'display "T1_CHI2=" %10.6f r(chi2)',
      'display "T1_DF=" r(df)',
      'display "T1_P=" %10.6f r(p)',
      "test [Uninsure]",
      'display "T2_CHI2=" %10.6f r(chi2)',
      'display "T2_DF=" r(df)',
      'display "T2_P=" %10.6f r(p)',
      "test [Prepaid]: 2.site 3.site",
      'display "T3_CHI2=" %10.6f r(chi2)',
      'display "T3_DF=" r(df)',
      'display "T3_P=" %10.6f r(p)',
      "test [Prepaid=Uninsure]",
      'display "T4_CHI2=" %10.6f r(chi2)',
      'display "T4_DF=" r(df)',
      'display "T4_P=" %10.6f r(p)',
      "test [Prepaid=Uninsure]: 2.site 3.site",
      'display "T5_CHI2=" %10.6f r(chi2)',
      'display "T5_DF=" r(df)',
      'display "T5_P=" %10.6f r(p)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "chi2\\(\\s*4\\)\\s*=\\s*19\\.74")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0006")
  expect_equal(manual_num(res, "T1_CHI2"), 19.7401, tolerance = 1e-3)
  expect_equal(manual_num(res, "T1_DF"), 4)
  expect_equal(manual_num(res, "T1_P"), 0.000562, tolerance = 1e-5)

  expect_manual_output_match(res, "chi2\\(\\s*5\\)\\s*=\\s*9\\.31")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0973")
  expect_equal(manual_num(res, "T2_CHI2"), 9.3098, tolerance = 1e-3)
  expect_equal(manual_num(res, "T2_DF"), 5)
  expect_equal(manual_num(res, "T2_P"), 0.097326, tolerance = 1e-5)

  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*10\\.78")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0046")
  expect_equal(manual_num(res, "T3_CHI2"), 10.7754, tolerance = 1e-3)
  expect_equal(manual_num(res, "T3_DF"), 2)
  expect_equal(manual_num(res, "T3_P"), 0.004572, tolerance = 1e-5)

  expect_manual_output_match(res, "chi2\\(\\s*5\\)\\s*=\\s*13\\.80")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0169")
  expect_equal(manual_num(res, "T4_CHI2"), 13.8050, tolerance = 1e-3)
  expect_equal(manual_num(res, "T4_DF"), 5)
  expect_equal(manual_num(res, "T4_P"), 0.016897, tolerance = 1e-5)

  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*12\\.68")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0018")
  expect_equal(manual_num(res, "T5_CHI2"), 12.6753, tolerance = 1e-3)
  expect_equal(manual_num(res, "T5_DF"), 2)
  expect_equal(manual_num(res, "T5_P"), 0.001768, tolerance = 1e-5)
})

test_that("mlogitpostestimation: example 5 test [3] numeric equation selector", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "test [3]",
      'display "T2B_CHI2=" %10.6f r(chi2)',
      'display "T2B_DF=" r(df)',
      'display "T2B_P=" %10.6f r(p)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "chi2\\(\\s*5\\)\\s*=\\s*9\\.31")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0973")
  expect_equal(manual_num(res, "T2B_CHI2"), 9.3098, tolerance = 1e-3)
  expect_equal(manual_num(res, "T2B_DF"), 5)
  expect_equal(manual_num(res, "T2B_P"), 0.097326, tolerance = 1e-5)
})

test_that("mlogitpostestimation: example 5 test arbitrary linear expression", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age i.male i.nonwhite i.site",
      "test ([Prepaid]age+[Uninsure]2.site)/2 = 2-[Uninsure]1.nonwhite",
      'display "T6_CHI2=" %10.6f r(chi2)',
      'display "T6_DF=" r(df)',
      'display "T6_P=" %10.6f r(p)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*22\\.45")
  expect_manual_output_match(res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0000")
  expect_equal(manual_num(res, "T6_CHI2"), 22.45, tolerance = 0.01)
  expect_equal(manual_num(res, "T6_DF"), 1)
  expect_equal(manual_num(res, "T6_P"), 0.0, tolerance = 1e-4)
})
