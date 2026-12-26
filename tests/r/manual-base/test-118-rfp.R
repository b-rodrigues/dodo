# Stata 19 Base Reference Manual — fp
# https://www.stata.com/manuals/rfp.pdf
#
# Covers every runnable offline example in the manual:
#   Intro (auto.dta, pp. 9-10):
#     use "auto.dta", clear
#     replace weight = weight/1000
#     fp <weight>: regress mpg <weight> foreign
#     fp <weight>, fp(-.5) replace: regress mpg <weight> foreign
#     fp generate wgt_nsqrt=weight^(-.5)
#     regress mpg wgt_nsqrt foreign
#   Scaling (auto.dta, pp. 12-13):
#     use "auto.dta", clear
#     fp <weight>, fp(-.5) scale(0 1000): regress mpg <weight> foreign
#     notes weight_1
#   Centering (auto.dta, p. 13):
#     use "auto.dta", clear
#     fp <weight>, fp(-.5) scale(0 1000) center: regress mpg <weight> foreign
#   Example 1 (igg.dta, pp. 14-17):
#     use "igg.dta", clear
#     fp <age>, scale center: regress sqrtigg <age>
#     fp <age>, dimension(4) center replace: regress sqrtigg <age>
#     fp <age>, center fp(1 2 3 4) replace: regress sqrtigg <age>
#     predict fit1
#     label variable fit1 "Quartic"
#     fp <age>, center fp(-2 2) replace: regress sqrtigg <age>
#     predict fit2
#     label variable fit2 "FP 2"
#     scatter sqrtigg fit1 fit2 age, c(. l l) m(o i i) msize(small) ///
#       lpattern(. -_.) ytitle("Square root of IgG") xtitle("Age (years)")
#   Example 2 (legulcer2.dta, pp. 18-19):
#     use "legulcer2.dta", clear
#     stset ttevent, fail(healed)
#     quietly sum age; replace age = age - r(mean)
#     quietly sum ulcarea; replace ulcarea = ulcarea - r(mean)
#     fp <mthson>, center scale nohr: stcox <mthson> age ulcarea deepppg treat
#     fp <mthson>, replace center scale nohr fp(-.5): stcox <mthson> age ulcarea deepppg treat
#   Example 3 (smoking.dta, pp. 19-21):
#     use "smoking.dta", clear
#     quietly sum age; replace age = age - r(mean)
#     generate byte nonsmoker = cond(cigs==0, 1, 0) if cigs < .
#     fp <cigs>, zero: logit all10 <cigs> nonsmoker age
#     fp <cigs>, catzero replace: logit all10 <cigs> age
#     fp <cigs>, catzero replace fp(0): logit all10 <cigs> age

test_that("fp: auto.dta intro FP2 search and fixed fp(-.5) model", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "replace weight = weight/1000",
      "fp <weight>: regress mpg <weight> foreign",
      'display "E1_N=" e(N)',
      'display "E1_DFM=" e(df_m)',
      'display "E1_DFR=" e(df_r)',
      'display "E1_F=" e(F)',
      'display "E1_R2=" e(r2)',
      'display "E1_R2A=" e(r2_a)',
      'display "E1_RMSE=" e(rmse)',
      'display "E1_FP_DIM=" e(fp_dimension)',
      'display "E1_FP_DF2=" e(fp_compare_df2)',
      'display "E1_FP_CTYPE=" e(fp_compare_type)',
      'display "E1_FP_VAR=" e(fp_variable)',
      'display "E1_FP_TERMS=" e(fp_terms)',
      'display "E1_FP_FP1=" el(e(fp_fp),1,1)',
      'display "E1_FP_FP2=" el(e(fp_fp),1,2)',
      "fp <weight>, fp(-.5) replace: regress mpg <weight> foreign",
      'display "E2_N=" e(N)',
      'display "E2_F=" e(F)',
      'display "E2_R2=" e(r2)',
      'display "E2_R2A=" e(r2_a)',
      'display "E2_RMSE=" e(rmse)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Default FP2 search on auto.dta (p. 9): 44 models, best powers (-2, -2).
  expect_manual_output_match(res, "\\(fitting 44 models\\)")
  expect_manual_output_match(res, "Fractional polynomial comparisons:")
  expect_manual_row_approx(res, "^\\s*omitted\\b", c(4, 456.347, 5.356, 75.216, 0.000), tol = 5e-4, label = "auto omitted")
  expect_manual_row_approx(res, "^\\s*linear\\b", c(3, 388.366, 3.407, 7.236, 0.082, 1), tol = 5e-4, label = "auto linear")
  expect_manual_row_approx(res, "^\\s*m = 1\\b", c(2, 381.806, 3.259, 0.675, 0.733, -0.5), tol = 5e-4, label = "auto m=1")
  expect_manual_output_match(res, "m = 2\\s+0\\s+381\\.131\\s+3\\.268\\s+0\\.000\\s+--\\s+-2\\s+-2")
  expect_manual_output_match(res, "F\\(df,\\s*68\\)")

  # Regression ANOVA, header, and coefficient table (p. 9).
  expect_manual_row_approx(res, "^\\s*Model\\b", c(1696.05949, 3, 565.353163), tol = 1e-4, label = "auto FP2 Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(747.399969, 70, 10.6771424), tol = 1e-4, label = "auto FP2 Residual")
  expect_manual_row_approx(res, "^\\s*Total\\b", c(2443.45946, 73, 33.4720474), tol = 1e-4, label = "auto FP2 Total")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+74")
  expect_manual_output_match(res, "F\\(3, 70\\)\\s+=\\s+52\\.95")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6941")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.6810")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+3\\.2676")
  expect_manual_row_approx(res, "^\\s*weight_1\\b", c(15.88527, 20.60329, 0.77, 0.443, -25.20669, 56.97724), tol = 5e-5, label = "auto FP2 weight_1")
  expect_manual_row_approx(res, "^\\s*weight_2\\b", c(127.9349, 47.53106, 2.69, 0.009, 33.13723, 222.7326), tol = 5e-4, label = "auto FP2 weight_2")
  expect_manual_row_approx(res, "^\\s*foreign\\b", c(-2.222515, 1.053782, -2.11, 0.039, -4.324218, -0.1208131), tol = 5e-6, label = "auto FP2 foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(3.705981, 3.367949, 1.10, 0.275, -3.011182, 10.42314), tol = 5e-5, label = "auto FP2 _cons")

  # Stored e() results (pp. 9, 22).
  expect_equal(manual_num(res, "E1_N"), 74)
  expect_equal(manual_num(res, "E1_DFM"), 3)
  expect_equal(manual_num(res, "E1_DFR"), 70)
  expect_equal(manual_num(res, "E1_F"), 52.95, tolerance = 5e-3)
  expect_equal(manual_num(res, "E1_R2"), 0.6941, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_R2A"), 0.6810, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_RMSE"), 3.2676, tolerance = 5e-5)
  expect_equal(manual_num(res, "E1_FP_DIM"), 2)
  expect_equal(manual_num(res, "E1_FP_DF2"), 68)
  expect_identical(manual_tag(res, "E1_FP_CTYPE"), "F")
  expect_identical(manual_tag(res, "E1_FP_VAR"), "weight")
  expect_identical(manual_tag(res, "E1_FP_TERMS"), "weight_1 weight_2")
  expect_equal(manual_num(res, "E1_FP_FP1"), -2)
  expect_equal(manual_num(res, "E1_FP_FP2"), -2)

  # Fixed FP1 power (-.5) model (p. 10).
  expect_manual_output_match(res, "->\\s*regress mpg weight_1 foreign")
  expect_manual_row_approx(res, "^\\s*Model\\b", c(1689.20865, 2, 844.604325), tol = 5e-4, label = "auto FP(-.5) Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(754.25081, 71, 10.6232508), tol = 5e-4, label = "auto FP(-.5) Residual")
  expect_manual_output_match(res, "F\\(2, 71\\)\\s+=\\s+79\\.51")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6913")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.6826")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+3\\.2593")
  expect_manual_row_approx(res, "^\\s*weight_1\\b", c(66.89665, 6.021749, 11.11, 0.000, 54.88963, 78.90368), tol = 5e-5, label = "auto FP(-.5) weight_1")
  expect_manual_row_approx(res, "^\\s*foreign\\b", c(-2.095622, 1.043513, -2.01, 0.048, -4.176329, -0.0149157), tol = 5e-6, label = "auto FP(-.5) foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(-17.58651, 3.397992, -5.18, 0.000, -24.36192, -10.81111), tol = 5e-5, label = "auto FP(-.5) _cons")
  expect_equal(manual_num(res, "E2_N"), 74)
  expect_equal(manual_num(res, "E2_F"), 79.51, tolerance = 5e-3)
  expect_equal(manual_num(res, "E2_R2"), 0.6913, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_R2A"), 0.6826, tolerance = 5e-5)
  expect_equal(manual_num(res, "E2_RMSE"), 3.2593, tolerance = 5e-5)
})

test_that("fp: auto.dta fp generate wgt_nsqrt=weight^(-.5) and regress (p. 10)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "replace weight = weight/1000",
      "fp generate wgt_nsqrt=weight^(-.5)",
      'display "R_FP_VAR=" r(fp_variable)',
      'display "R_FP_TERMS=" r(fp_terms)',
      'display "R_FP_FP1=" el(r(fp_fp),1,1)',
      "regress mpg wgt_nsqrt foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "R_FP_VAR"), "weight")
  expect_identical(manual_tag(res, "R_FP_TERMS"), "wgt_nsqrt_1")
  expect_equal(manual_num(res, "R_FP_FP1"), -0.5)
  expect_manual_row_approx(res, "^\\s*Model\\b", c(1689.20874, 2, 844.604371), tol = 5e-4)
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(754.250718, 71, 10.6232495), tol = 5e-4)
  expect_manual_output_match(res, "F\\(2, 71\\)\\s+=\\s+79\\.51")
  expect_manual_row_approx(res, "^\\s*wgt_nsqrt_1\\b", c(66.89665, 6.021748, 11.11, 0.000, 54.88963, 78.90368), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\b", c(-2.095622, 1.043513, -2.01, 0.048, -4.176328, -0.0149155), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(-17.58651, 3.397991, -5.18, 0.000, -24.36191, -10.81111), tol = 5e-5)
})

test_that("fp: auto.dta scaling option scale(0 1000) and variable notes (pp. 12-13)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "fp <weight>, fp(-.5) scale(0 1000): regress mpg <weight> foreign",
      'display "E_FP_SA=" e(fp_scale_a)',
      'display "E_FP_SB=" e(fp_scale_b)',
      'display "E_FP_VAR=" e(fp_variable)',
      'display "E_FP_TERMS=" e(fp_terms)',
      "quietly summarize weight",
      'display "W_MEAN=" r(mean)',
      "notes weight_1"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "->\\s*regress mpg weight_1 foreign")
  expect_manual_output_match(res, "F\\(2, 71\\)\\s+=\\s+79\\.51")
  expect_manual_row_approx(res, "^\\s*weight_1\\b", c(66.89665, 6.021749, 11.11, 0.000, 54.88963, 78.90368), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\b", c(-2.095622, 1.043513, -2.01, 0.048, -4.176329, -0.0149159), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(-17.58651, 3.397992, -5.18, 0.000, -24.36192, -10.81111), tol = 5e-5)

  # weight itself must not be modified.
  expect_equal(manual_num(res, "W_MEAN"), mean(manual_auto_df()$weight), tolerance = 1e-6)

  # Stored scaling metadata and variable notes (pp. 13, 22).
  expect_equal(manual_num(res, "E_FP_SA"), 0)
  expect_equal(manual_num(res, "E_FP_SB"), 1000)
  expect_identical(manual_tag(res, "E_FP_VAR"), "weight")
  expect_identical(manual_tag(res, "E_FP_TERMS"), "weight_1")
  expect_manual_output_match(res, "weight_1:")
  expect_manual_output_match(res, "a=0\\s+and\\s+b=1000")
})

test_that("fp: auto.dta centering option with scale(0 1000) (p. 13)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "fp <weight>, fp(-.5) scale(0 1000) center: regress mpg <weight> foreign",
      'display "E_FP_SA=" e(fp_scale_a)',
      'display "E_FP_SB=" e(fp_scale_b)',
      'display "E_FP_CM=" e(fp_center_mean)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "->\\s*regress mpg weight_1 foreign")
  expect_manual_output_match(res, "F\\(2, 71\\)\\s+=\\s+79\\.51")
  expect_manual_row_approx(res, "^\\s*weight_1\\b", c(66.89665, 6.021749, 11.11, 0.000, 54.88963, 78.90368), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*foreign\\b", c(-2.095622, 1.043513, -2.01, 0.048, -4.176329, -0.0149159), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(20.91163, 0.4624143, 45.22, 0.000, 19.9896, 21.83366), tol = 5e-5)

  expect_equal(manual_num(res, "E_FP_SA"), 0)
  expect_equal(manual_num(res, "E_FP_SB"), 1000)
  expect_equal(manual_num(res, "E_FP_CM"), mean(manual_auto_df()$weight) / 1000, tolerance = 1e-6)
})

test_that("fp: manual example 1 igg.dta FP2 selection, FP4, quartic, and fixed FP2 models", {
  res <- run_manual_example(
    c(
      'use "igg.dta", clear',
      "fp <age>, scale center: regress sqrtigg <age>",
      'display "FP2_DIM=" e(fp_dimension)',
      'display "FP2_DF2=" e(fp_compare_df2)',
      'display "FP2_CM=" e(fp_center_mean)',
      'display "FP2_VAR=" e(fp_variable)',
      'display "FP2_TERMS=" e(fp_terms)',
      'display "FP2_CTYPE=" e(fp_compare_type)',
      'display "FP2_P1=" el(e(fp_fp),1,1)',
      'display "FP2_P2=" el(e(fp_fp),1,2)',
      "fp <age>, dimension(4) center replace: regress sqrtigg <age>",
      'display "FP4_DIM=" e(fp_dimension)',
      'display "FP4_DF2=" e(fp_compare_df2)',
      "fp <age>, center fp(1 2 3 4) replace: regress sqrtigg <age>",
      "predict fit1",
      'label variable fit1 "Quartic"',
      "fp <age>, center fp(-2 2) replace: regress sqrtigg <age>",
      "predict fit2",
      'label variable fit2 "FP 2"'
    ),
    data = "igg"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Default FP2 search: 44 models, best powers (-2, 2) (p. 14).
  expect_manual_output_match(res, "\\(fitting 44 models\\)")
  expect_manual_output_match(res, "Fractional polynomial comparisons:")
  expect_manual_output_match(res, "omitted\\s+4\\s+427\\.539\\s+0\\.497\\s+108\\.090\\s+0\\.000")
  expect_manual_output_match(res, "linear\\s+3\\s+337\\.561\\s+0\\.428\\s+18\\.113\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "m = 1\\s+2\\s+327\\.436\\s+0\\.421\\s+7\\.987\\s+0\\.020\\s+0")
  expect_manual_output_match(res, "m = 2\\s+0\\s+319\\.448\\s+0\\.416\\s+0\\.000\\s+--\\s+-2 2")
  expect_manual_output_match(res, "F\\(df,\\s*293\\)")
  expect_manual_row_approx(res, "^\\s*Model\\b", c(22.2846976, 2, 11.1423488), tol = 1e-5, label = "igg FP2 Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(50.9676492, 295, 0.172771692), tol = 1e-5, label = "igg FP2 Residual")
  expect_manual_row_approx(res, "^\\s*Total\\b", c(73.2523469, 297, 0.246640898), tol = 1e-5, label = "igg FP2 Total")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+298")
  expect_manual_output_match(res, "F\\(2, 295\\)\\s+=\\s+64\\.49")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3042")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.2995")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.41566")
  expect_manual_output_match(res, "age_1\\s+-\\s*\\.1562156\\s+\\.027416\\s+-5\\.70\\s+0\\.000\\s+-\\s*\\.2101713\\s+-\\s*\\.10226")
  expect_manual_output_match(res, "age_2\\s+\\.0148405\\s+\\.0027767\\s+5\\.34\\s+0\\.000\\s+\\.0093757\\s+\\.0203052")
  expect_manual_output_match(res, "_cons\\s+2\\.283145\\s+\\.0305739\\s+74\\.68\\s+0\\.000\\s+2\\.222974\\s+2\\.343315")

  # Stored e() results for FP2 (p. 22).
  d_igg <- as.data.frame(haven::read_dta(manual_data_path("igg")))
  expect_equal(manual_num(res, "FP2_DIM"), 2)
  expect_equal(manual_num(res, "FP2_DF2"), 293)
  expect_equal(manual_num(res, "FP2_CM"), mean(d_igg$age), tolerance = 1e-6)
  expect_identical(manual_tag(res, "FP2_VAR"), "age")
  expect_identical(manual_tag(res, "FP2_TERMS"), "age_1 age_2")
  expect_identical(manual_tag(res, "FP2_CTYPE"), "F")
  expect_equal(manual_num(res, "FP2_P1"), -2)
  expect_equal(manual_num(res, "FP2_P2"), 2)

  # FP4 search: 494 models, best powers (0 3 3 3) (p. 15).
  expect_manual_output_match(res, "\\(fitting 494 models\\)")
  expect_manual_output_match(res, "omitted\\s+8\\s+427\\.539\\s+0\\.497\\s+109\\.795\\s+0\\.000")
  expect_manual_output_match(res, "linear\\s+7\\s+337\\.561\\s+0\\.428\\s+19\\.818\\s+0\\.007\\s+1")
  expect_manual_output_match(res, "m = 1\\s+6\\s+327\\.436\\s+0\\.421\\s+9\\.692\\s+0\\.149\\s+0")
  expect_manual_output_match(res, "m = 2\\s+4\\s+319\\.448\\s+0\\.416\\s+1\\.705\\s+0\\.798\\s+-2 2")
  expect_manual_output_match(res, "m = 3\\s+2\\s+319\\.275\\s+0\\.416\\s+1\\.532\\s+0\\.476\\s+-2 1 1")
  expect_manual_output_match(res, "m = 4\\s+0\\s+317\\.744\\s+0\\.416\\s+0\\.000\\s+--\\s+0 3 3 3")
  expect_manual_output_match(res, "F\\(df,\\s*289\\)")
  expect_manual_row_approx(res, "^\\s*Model\\b", c(22.5754541, 4, 5.64386353), tol = 1e-5, label = "igg FP4 Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(50.6768927, 293, 0.172958678), tol = 1e-5, label = "igg FP4 Residual")
  expect_manual_output_match(res, "F\\(4, 293\\)\\s+=\\s+32\\.63")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3082")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.2987")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.41588")
  expect_manual_output_match(res, "age_1\\s+\\.8761824\\s+\\.1898721\\s+4\\.61\\s+0\\.000\\s+\\.5024962\\s+1\\.249869")
  expect_manual_output_match(res, "age_2\\s+-\\s*\\.1922029\\s+\\.0684934\\s+-2\\.81\\s+0\\.005\\s+-\\s*\\.3270044\\s+-\\s*\\.0574015")
  expect_manual_output_match(res, "age_3\\s+\\.2043794\\s+\\.074947\\s+2\\.73\\s+0\\.007\\s+\\.0568767\\s+\\.3518821")
  expect_manual_output_match(res, "age_4\\s+-\\s*\\.0560067\\s+\\.0212969\\s+-2\\.63\\s+0\\.009\\s+-\\s*\\.097921\\s+-\\s*\\.0140924")
  expect_manual_output_match(res, "_cons\\s+2\\.238735\\s+\\.0482705\\s+46\\.38\\s+0\\.000\\s+2\\.143734\\s+2\\.333736")
  expect_equal(manual_num(res, "FP4_DIM"), 4)
  expect_equal(manual_num(res, "FP4_DF2"), 289)

  # Conventional quartic fp(1 2 3 4) (p. 16).
  expect_manual_output_match(res, "->\\s*regress sqrtigg age_1 age_2 age_3 age_4")
  expect_manual_row_approx(res, "^\\s*Model\\b", c(22.5835458, 4, 5.64588646), tol = 1e-5, label = "igg quartic Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(50.668801, 293, 0.172931061), tol = 1e-5, label = "igg quartic Residual")
  expect_manual_output_match(res, "F\\(4, 293\\)\\s+=\\s+32\\.65")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3083")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.2989")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.41585")
  expect_manual_output_match(res, "age_1\\s+2\\.047831\\s+\\.4595962\\s+4\\.46\\s+0\\.000\\s+1\\.143302\\s+2\\.952359")
  expect_manual_output_match(res, "age_2\\s+-1\\.058902\\s+\\.2822803\\s+-3\\.75\\s+0\\.000\\s+-1\\.614456\\s+-\\s*\\.5033479")
  expect_manual_output_match(res, "age_3\\s+\\.2284917\\s+\\.0667591\\s+3\\.42\\s+0\\.001\\s+\\.0971037\\s+\\.3598798")
  expect_manual_output_match(res, "age_4\\s+-\\s*\\.0168534\\s+\\.0053321\\s+-3\\.16\\s+0\\.002\\s+-\\s*\\.0273475\\s+-\\s*\\.0063594")
  expect_manual_output_match(res, "_cons\\s+2\\.240012\\s+\\.0480157\\s+46\\.65\\s+0\\.000\\s+2\\.145512\\s+2\\.334511")

  # Explicit FP2 powers (-2 2) reproduce the selected FP2 model (p. 16).
  expect_manual_output_match(res, "->\\s*regress sqrtigg age_1 age_2")
  expect_manual_output_match(res, "F\\(2, 295\\)\\s+=\\s+64\\.49")
  expect_gte(sum(grepl("age_1\\s+-\\s*\\.1562156\\s+\\.027416", res$lines)), 2L)
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
})

test_that("fp: manual example 1 scatter plot of quartic vs FP2 fits (p. 17)", {
  res <- run_manual_example(
    c(
      'use "igg.dta", clear',
      "fp <age>, center fp(1 2 3 4) replace: regress sqrtigg <age>",
      "predict fit1",
      'label variable fit1 "Quartic"',
      "fp <age>, center fp(-2 2) replace: regress sqrtigg <age>",
      "predict fit2",
      'label variable fit2 "FP 2"',
      'scatter sqrtigg fit1 fit2 age, c(. l l) m(o i i) msize(small) lpattern(. -_.) ytitle("Square root of IgG") xtitle("Age (years)")',
      "graph export igg_fp.svg, replace"
    ),
    data = "igg"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "igg_fp.svg")
  svg_path <- file.path(res$workdir, "igg_fp.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("Square root of IgG", svg, fixed = TRUE))
    expect_true(grepl("Age (years)", svg, fixed = TRUE))
    expect_true(grepl("Quartic", svg, fixed = TRUE))
    expect_true(grepl("FP 2", svg, fixed = TRUE))
  }
})

test_that("fp: manual example 2 legulcer2.dta Cox regression (stcox, pp. 18-19)", {
  res <- run_manual_example(
    c(
      'use "legulcer2.dta", clear',
      "stset ttevent, fail(healed)",
      "quietly sum age",
      "replace age = age - r(mean)",
      "quietly sum ulcarea",
      "replace ulcarea = ulcarea - r(mean)",
      "fp <mthson>, center scale nohr: stcox <mthson> age ulcarea deepppg treat",
      'display "COX_CTYPE=" e(fp_compare_type)',
      'display "COX_DIM=" e(fp_dimension)',
      "fp <mthson>, replace center scale nohr fp(-.5): stcox <mthson> age ulcarea deepppg treat"
    ),
    data = "legulcer2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(fitting 44 models\\)")
  expect_manual_row_approx(res, "^\\s*omitted\\b", c(4, 754.345, 17.636, 0.001), tol = 5e-4, label = "stcox omitted")
  expect_manual_row_approx(res, "^\\s*linear\\b", c(3, 751.680, 14.971, 0.002, 1), tol = 5e-4, label = "stcox linear")
  expect_manual_row_approx(res, "^\\s*m = 1\\b", c(2, 738.969, 2.260, 0.323, -0.5), tol = 5e-4, label = "stcox m=1")
  expect_manual_output_match(res, "m = 2\\s+0\\s+736\\.709\\s+0\\.000\\s+--\\s+\\.5\\s+\\.5")
  expect_manual_output_match(res, "LR chi2\\(6\\)\\s+=\\s+108\\.59")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-368\\.35446")
  expect_manual_row_approx(res, "^\\s*mthson_1\\b", c(-2.81425, 0.6996385, -4.02, 0.000, -4.185516, -1.442984), tol = 5e-5, label = "stcox FP2 mthson_1")
  expect_manual_row_approx(res, "^\\s*mthson_2\\b", c(1.541451, 0.4703143, 3.28, 0.001, 0.6196521, 2.46325), tol = 5e-5, label = "stcox FP2 mthson_2")
  expect_manual_row_approx(res, "^\\s*age\\b", c(-0.0261111, 0.0087983, -2.97, 0.003, -0.0433556, -0.0088667), tol = 5e-6, label = "stcox FP2 age")
  expect_manual_row_approx(res, "^\\s*ulcarea\\b", c(-0.0017491, 0.000359, -4.87, 0.000, -0.0024527, -0.0010455), tol = 5e-6, label = "stcox FP2 ulcarea")
  expect_manual_row_approx(res, "^\\s*deepppg\\b", c(-0.5850499, 0.2163173, -2.70, 0.007, -1.009024, -0.1610758), tol = 5e-5, label = "stcox FP2 deepppg")
  expect_manual_row_approx(res, "^\\s*treat\\b", c(-0.1624663, 0.2171048, -0.75, 0.454, -0.5879838, 0.2630513), tol = 5e-5, label = "stcox FP2 treat")
  expect_identical(manual_tag(res, "COX_CTYPE"), "chi2")
  expect_equal(manual_num(res, "COX_DIM"), 2)

  # Fixed FP1 model (-.5) (p. 19).
  expect_manual_output_match(res, "->\\s*stcox mthson_1 age ulcarea deepppg treat")
  expect_manual_output_match(res, "LR chi2\\(5\\)\\s+=\\s+106\\.33")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-369\\.48426")
  expect_manual_row_approx(res, "^\\s*mthson_1\\b", c(0.1985592, 0.0493922, 4.02, 0.000, 0.1017523, 0.2953662), tol = 5e-5, label = "stcox FP1 mthson_1")
  expect_manual_row_approx(res, "^\\s*age\\b", c(-0.02691, 0.0087875, -3.06, 0.002, -0.0441331, -0.0096868), tol = 5e-6, label = "stcox FP1 age")
  expect_manual_row_approx(res, "^\\s*ulcarea\\b", c(-0.0017416, 0.0003482, -5.00, 0.000, -0.0024241, -0.0010591), tol = 5e-6, label = "stcox FP1 ulcarea")
  expect_manual_row_approx(res, "^\\s*deepppg\\b", c(-0.5740759, 0.2185134, -2.63, 0.009, -1.002354, -0.1457975), tol = 5e-5, label = "stcox FP1 deepppg")
  expect_manual_row_approx(res, "^\\s*treat\\b", c(-0.1798575, 0.2175726, -0.83, 0.408, -0.6062921, 0.246577), tol = 5e-5, label = "stcox FP1 treat")
})

test_that("fp: manual example 3 smoking.dta logistic regression zero and catzero (pp. 19-21)", {
  res <- run_manual_example(
    c(
      'use "smoking.dta", clear',
      "quietly sum age",
      "replace age = age - r(mean)",
      "generate byte nonsmoker = cond(cigs==0, 1, 0) if cigs < .",
      "fp <cigs>, zero: logit all10 <cigs> nonsmoker age",
      'display "ZERO_FLAG=" e(fp_zero)',
      "fp <cigs>, catzero replace: logit all10 <cigs> age",
      'display "CATZERO_FLAG=" e(fp_catzero)',
      "fp <cigs>, catzero replace fp(0): logit all10 <cigs> age"
    ),
    data = "smoking"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # zero option (p. 20).
  expect_manual_row_approx(res, "^\\s*omitted\\b", c(4, 9990.804, 46.096, 0.000), tol = 5e-4, label = "logit zero omitted")
  expect_manual_row_approx(res, "^\\s*linear\\b", c(3, 9958.801, 14.093, 0.003, 1), tol = 5e-4, label = "logit zero linear")
  expect_manual_row_approx(res, "^\\s*m = 1\\b", c(2, 9946.603, 1.895, 0.388, 0), tol = 5e-4, label = "logit zero m=1")
  expect_manual_output_match(res, "m = 2\\s+0\\s+9944\\.708\\s+0\\.000\\s+--\\s+-1\\s+-1")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+17,260")
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s+=\\s+1029\\.03")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-4972\\.3539")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.0938")
  expect_manual_row_approx(res, "^\\s*cigs_1\\b", c(-1.285867, 0.3358483, -3.83, 0.000, -1.944117, -0.6276162), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*cigs_2\\b", c(-1.982424, 0.572109, -3.47, 0.001, -3.103736, -0.8611106), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*nonsmoker\\b", c(-1.223749, 0.1119583, -10.93, 0.000, -1.443183, -1.004315), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*age\\b", c(0.1194541, 0.0045818, 26.07, 0.000, 0.1104739, 0.1284343), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(-1.591489, 0.1052078, -15.13, 0.000, -1.797693, -1.385286), tol = 5e-5)
  expect_identical(manual_tag(res, "ZERO_FLAG"), "zero")

  # catzero option (p. 21).
  expect_manual_row_approx(res, "^\\s*omitted\\b", c(5, 10175.75, 231.047, 0.000), tol = 5e-3, label = "logit catzero omitted")
  expect_manual_row_approx(res, "^\\s*cigs_0\\b", c(-1.223749, 0.1119583, -10.93, 0.000, -1.443183, -1.004315), tol = 5e-5)
  expect_identical(manual_tag(res, "CATZERO_FLAG"), "catzero")

  # catzero with fixed fp(0) (p. 21).
  expect_manual_output_match(res, "->\\s*logit all10 cigs_0 cigs_1 age")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s+=\\s+1027\\.13")
  expect_manual_output_match(res, "Log likelihood\\s+=\\s+-4973\\.3016")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.0936")
  expect_manual_row_approx(res, "^\\s*cigs_0\\b", c(0.1883732, 0.1553093, 1.21, 0.225, -0.1160274, 0.4927738), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*cigs_1\\b", c(0.3469842, 0.0543552, 6.38, 0.000, 0.2404499, 0.4535185), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*age\\b", c(0.1194976, 0.0045818, 26.08, 0.000, 0.1105174, 0.1284778), tol = 5e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(-3.003767, 0.1514909, -19.83, 0.000, -3.300683, -2.70685), tol = 5e-5)
})

test_that("fp: omitting zero/scale with nonpositive cigs returns nonpositive error (p. 20)", {
  res <- run_manual_example(
    c(
      'use "smoking.dta", clear',
      "generate byte nonsmoker = cond(cigs==0, 1, 0) if cigs < .",
      "fp <cigs>: logit all10 <cigs> nonsmoker age"
    ),
    data = "smoking"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_true(res$status != 0L, info = res$output)
  expect_manual_output_match(res, "(?i)nonpositive|<=\\s*0|must be.*positive|greater than 0")
})

test_that("fp: R oracle reproduces centered FP2 and quartic coefficients", {
  d <- as.data.frame(haven::read_dta(manual_data_path("igg")))
  x <- as.numeric(d$age)
  y <- as.numeric(d$sqrtigg)
  c0 <- mean(x)

  fit_fp2 <- lm(y ~ I(x^-2 - c0^-2) + I(x^2 - c0^2))
  expect_equal(unname(coef(fit_fp2)),
               c(2.283145, -0.1562156, 0.0148405), tolerance = 5e-5)
  expect_equal(summary(fit_fp2)$r.squared, 0.3042, tolerance = 5e-4)
  expect_equal(summary(fit_fp2)$adj.r.squared, 0.2995, tolerance = 5e-4)

  fit_q <- lm(y ~ I(x - c0) + I(x^2 - c0^2) +
                I(x^3 - c0^3) + I(x^4 - c0^4))
  expect_equal(unname(coef(fit_q)),
               c(2.240012, 2.047831, -1.058902, 0.2284917, -0.0168534),
               tolerance = 5e-5)
  expect_equal(summary(fit_q)$r.squared, 0.3083, tolerance = 5e-4)
})
