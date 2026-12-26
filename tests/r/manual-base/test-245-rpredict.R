# Stata 19 Base Reference Manual — predict
# https://www.stata.com/manuals/rpredict.pdf
#
# Covers Remarks and examples:
#   - Example 1: estimation-sample predictions (if e(sample)) after regress.
#   - Example 2: out-of-sample predictions on newautos.dta (r(111) when
#     lnweight is missing, then predictions after generate lnweight).
#   - Example 3: double residuals after regress.
#   - Example 4: single-equation binary outcome model (logistic) default pr & xb.
#   - Example 5: single-equation count model (poisson) with & without exposure/nooffset.
#   - Example 6: single-equation model score after logistic.
#   - Example 7: multiple-equation model (sureg) with equation(name) and equation(#1).
#   - Example 8: multiple-equation model scores after ologit (stub* and explicit list).

test_that("predict: manual example 1 estimation-sample predictions", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "regress mpg weight if foreign",
      "predict pmpg if e(sample)",
      "summarize if e(sample)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*22")
  expect_manual_output_match(res, "F\\(1,\\s*20\\)\\s*=\\s*17\\.47")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.4663")
  expect_manual_output_match(res, "weight\\s+-\\.010426\\s+\\.0024942\\s+-4\\.18\\s+0\\.000\\s+-\\.0156287\\s+-\\.0052232")
  expect_manual_output_match(res, "_cons\\s+48\\.9183\\s+5\\.871851\\s+8\\.33\\s+0\\.000\\s+36\\.66983\\s+61\\.16676")
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "\\(52 missing values generated\\)")
  expect_manual_output_match(res, "mpg\\s+22\\s+24\\.77273\\s+6\\.611187\\s+14\\s+41")
  expect_manual_output_match(res, "weight\\s+22\\s+2315\\.909\\s+433\\.0035\\s+1760\\s+3420")
  expect_manual_output_match(res, "pmpg\\s+22\\s+24\\.77273\\s+4\\.514476\\s+13\\.26152\\s+30\\.56861")
})

test_that("predict: manual example 2 out-of-sample predictions on newautos", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate lnweight = ln(weight)",
      "regress mpg weight lnweight foreign",
      'use "newautos.dta", clear',
      "list",
      "capture noisily predict mpg",
      'display "MISSING_VAR_RC=" _rc',
      "generate lnweight = ln(weight)",
      "predict mpg",
      "list"
    ),
    data = "newautos"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(3,\\s*70\\)\\s*=\\s*52\\.36")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6918")
  expect_manual_output_match(res, "weight\\s+\\.003304\\s+\\.0038995\\s+0\\.85\\s+0\\.400\\s+-\\.0044734\\s+\\.0110813")
  expect_manual_output_match(res, "lnweight\\s+-29\\.59133\\s+11\\.52018\\s+-2\\.57\\s+0\\.012\\s+-52\\.5676\\s+-6\\.615061")
  expect_manual_output_match(res, "foreign\\s+-2\\.125299\\s+1\\.052324\\s+-2\\.02\\s+0\\.047\\s+-4\\.224093\\s+-\\.0265044")
  expect_manual_output_match(res, "_cons\\s+248\\.0548\\s+80\\.37079\\s+3\\.09\\s+0\\.003\\s+87\\.76035\\s+408\\.3493")

  expect_manual_output_match(res, "variable lnweight not found")
  expect_identical(manual_tag(res, "MISSING_VAR_RC"), "111", info = res$output)

  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "Pont\\. Sunbird\\s+2690\\s+Domestic\\s+7\\.897296\\s+23\\.25097")
  expect_manual_output_match(res, "Volvo 260\\s+3170\\s+Foreign\\s+8\\.061487\\s+17\\.85295")
})

test_that("predict: manual example 3 double residuals", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate lnweight = ln(weight)",
      "regress mpg weight lnweight foreign",
      "predict double resid, residuals",
      "summarize resid"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Mean is exact zero up to IEEE-754 floating-point precision (~5e-14 vs Stata -1.31e-14).
  expect_manual_row_approx(res, "^\\s*resid\\s+", c(74, 0, 3.212091, -5.453078, 13.83719), tol = c(0, 1e-12, 1e-6, 1e-6, 1e-6))
})

test_that("predict: manual example 4 single-equation logistic pr and xb", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "logistic foreign mpg weight",
      "predict phat",
      "predict idxhat, xb",
      "summarize foreign phat idxhat",
      "generate phat2 = exp(idxhat)/(1+exp(idxhat))",
      "generate double diff = abs(phat - phat2)",
      "quietly summarize diff",
      'display "MAX_DIFF=" %12.4e r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(foreign\\)\\)")
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.4601885\\s+0\\s+1")
  expect_manual_output_match(res, "phat\\s+74\\s+\\.2972973\\s+\\.3052979\\s+\\.000729\\s+\\.8980594")
  expect_manual_output_match(res, "idxhat\\s+74\\s+-1\\.678202\\s+2\\.321509\\s+-7\\.223107\\s+2\\.175845")
  expect_lt(manual_num(res, "MAX_DIFF"), 1e-6)
})

test_that("predict: manual example 5 poisson without exposure", {
  res <- run_manual_example(
    c(
      'use "airline.dta", clear',
      "poisson injuries XYZowned",
      "predict injhat",
      "predict idx, xb",
      "generate exp_idx = exp(idx)",
      "summarize injuries injhat exp_idx idx"
    ),
    data = "airline"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option n assumed; predicted number of events\\)")
  expect_manual_output_match(res, "injuries\\s+9\\s+7\\.111111\\s+5\\.487359\\s+1\\s+19")
  expect_manual_output_match(res, "injhat\\s+9\\s+7\\.111111\\s+\\.8333333\\s+6\\s+7\\.666667")
  expect_manual_output_match(res, "exp_idx\\s+9\\s+7\\.111111\\s+\\.8333333\\s+6\\s+7\\.666667")
  expect_manual_output_match(res, "idx\\s+9\\s+1\\.955174\\s+\\.1225612\\s+1\\.791759\\s+2\\.036882")
})

test_that("predict: manual example 5 poisson with exposure and nooffset", {
  res <- run_manual_example(
    c(
      'use "airline.dta", clear',
      "poisson injuries XYZowned, exposure(n)",
      "predict double injhat",
      "predict double idx, xb",
      "generate double exp_idx = exp(idx)",
      "predict double idxn, xb nooffset",
      "generate double exp_idxn = exp(idxn)*n",
      "summarize injuries injhat exp_idx exp_idxn idx idxn"
    ),
    data = "airline"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option n assumed; predicted number of events\\)")
  expect_manual_output_match(res, "injuries\\s+9\\s+7\\.111111\\s+5\\.487359\\s+1\\s+19")
  expect_manual_output_match(res, "injhat\\s+9\\s+7\\.111111\\s+3\\.10936\\s+2\\.919621\\s+12\\.06158")
  expect_manual_output_match(res, "exp_idx\\s+9\\s+7\\.111111\\s+3\\.10936\\s+2\\.919621\\s+12\\.06158")
  expect_manual_output_match(res, "exp_idxn\\s+9\\s+7\\.111111\\s+3\\.10936\\s+2\\.919621\\s+12\\.06158")
  expect_manual_output_match(res, "idx\\s+9\\s+1\\.869722\\s+\\.4671044\\s+1\\.071454\\s+2\\.490025")
  expect_manual_output_match(res, "idxn\\s+9\\s+4\\.18814\\s+\\.1904042\\s+4\\.061204\\s+4\\.442013")
})

test_that("predict: manual example 6 single-equation logistic score", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "logistic foreign mpg weight",
      "predict double sc, score",
      "summarize sc"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Mean is exact zero up to IEEE-754 floating-point precision (1.7e-16 vs Stata -1.37e-12).
  expect_manual_row_approx(res, "^\\s*sc\\s+", c(74, 0, 0.3533133, -0.8760856, 0.8821309), tol = c(0, 1e-11, 1e-6, 1e-6, 1e-6))
})

test_that("predict: manual example 7 multiple-equation sureg with equation()", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sureg (price foreign displ) (weight foreign length)",
      "predict pred_p, equation(price)",
      "predict pred_w, equation(weight)",
      "summarize price pred_p weight pred_w",
      "predict pred_p1, equation(#1)",
      "generate double eq_diff = abs(pred_p - pred_p1)",
      "quietly summarize eq_diff",
      'display "EQ_MAX_DIFF=" %12.4e r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "price\\s+74\\s+2\\s+2202\\.447\\s+0\\.4348\\s+45\\.21\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+74\\s+2\\s+245\\.5238\\s+0\\.8988\\s+658\\.85\\s+0\\.0000")
  expect_manual_output_match(res, "foreign\\s+3137\\.894\\s+697\\.3805\\s+4\\.50\\s+0\\.000\\s+1771\\.054\\s+4504\\.735")
  expect_manual_output_match(res, "displacement\\s+23\\.06938\\s+3\\.443212\\s+6\\.70\\s+0\\.000\\s+16\\.32081\\s+29\\.81795")
  expect_manual_output_match(res, "_cons\\s+680\\.8438\\s+859\\.8142\\s+0\\.79\\s+0\\.428\\s+-1004\\.361\\s+2366\\.049")
  expect_manual_output_match(res, "foreign\\s+-154\\.883\\s+75\\.3204\\s+-2\\.06\\s+0\\.040\\s+-302\\.5082\\s+-7\\.257674")
  expect_manual_output_match(res, "length\\s+30\\.67594\\s+1\\.531981\\s+20\\.02\\s+0\\.000\\s+27\\.67331\\s+33\\.67856")
  expect_manual_output_match(res, "_cons\\s+-2699\\.498\\s+302\\.3912\\s+-8\\.93\\s+0\\.000\\s+-3292\\.173\\s+-2106\\.822")
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "pred_p\\s+74\\s+6165\\.257\\s+1678\\.805\\s+2664\\.81\\s+10485\\.33")
  expect_manual_output_match(res, "weight\\s+74\\s+3019\\.459\\s+777\\.1936\\s+1760\\s+4840")
  expect_manual_output_match(res, "pred_w\\s+74\\s+3019\\.459\\s+726\\.0468\\s+1501\\.602\\s+4447\\.996")
  expect_identical(manual_num(res, "EQ_MAX_DIFF"), 0)
})

test_that("predict: manual example 8 multiple-equation ologit scores stub and explicit list", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ologit rep78 mpg weight",
      "predict double sc*, scores",
      "summarize sc*",
      "predict double (sc_xb sc_1 sc_2 sc_3 sc_4), scores",
      "summarize sc_*"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Analytical ologit scores have exact mean 0 (~1e-17 vs Stata ~1e-10); SD/min/max match to 7 digits.
  expect_manual_row_approx(res, "^\\s*sc0\\s+", c(69, 0, 0.5337363, -0.9854088, 0.921433), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc1\\s+", c(69, 0, 0.186919, -0.2738537, 0.9854088), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc2\\s+", c(69, 0, 0.4061637, -0.5188487, 1.130178), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc3\\s+", c(69, 0, 0.5315368, -1.067351, 0.8194842), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc4\\s+", c(69, 0, 0.360525, -0.921433, 0.6140182), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))

  expect_manual_row_approx(res, "^\\s*sc_xb\\s+", c(69, 0, 0.5337363, -0.9854088, 0.921433), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc_1\\s+", c(69, 0, 0.186919, -0.2738537, 0.9854088), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc_2\\s+", c(69, 0, 0.4061637, -0.5188487, 1.130178), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc_3\\s+", c(69, 0, 0.5315368, -1.067351, 0.8194842), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
  expect_manual_row_approx(res, "^\\s*sc_4\\s+", c(69, 0, 0.360525, -0.921433, 0.6140182), tol = c(0, 1e-10, 1e-6, 1e-6, 1e-6))
})

