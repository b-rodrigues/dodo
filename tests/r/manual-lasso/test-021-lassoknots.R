# Manual entry: [LASSO] lassoknots — Display knot table after lasso estimation
# URL: https://www.stata.com/manuals/lassolassoknots.pdf

test_that("lassoknots: Examples 1-3 (linear, plugin, logit, dsregress for(), display(), steps, r(table))", {
  code <- '
use fakesurvey_vl.dta, clear
vl rebuild
lasso linear q104 $idemographics $ifactors $vlcontinuous, rseed(1234)
lassoknots
matrix TK = r(table)
display "K1_ROWS=" rowsof(TK)
display "K1_COLS=" colsof(TK)
lassoknots, display(nonzero r2 osr2 bic l1)

* After plugin, lassoknots displays single row
lasso linear q104 $idemographics $ifactors $vlcontinuous, selection(plugin)
lassoknots
matrix TP = r(table)
display "KP_ROWS=" rowsof(TP)

* After adaptive lasso, steps option
lasso linear q104 $idemographics $ifactors $vlcontinuous, selection(adaptive) rseed(1234)
lassoknots, steps

* After dsregress, for(depvar) and for(1bn.q41)
vl modify factors = factors - (q41)
vl move (q22) vlother
vl rebuild
dsregress q104 i.q41 q22, controls(($idemographics) $ifactors $vlcontinuous) selection(cv) rseed(1234)
lassoknots, for(q104)
matrix TDS = r(table)
display "KDS_ROWS=" rowsof(TDS)

* After auto alllambdas, verify exact knot sequence starts with weight & length
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
lassoknots
'
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  expect_gt(manual_num(res, "K1_ROWS"), 5)
  expect_gte(manual_num(res, "K1_COLS"), 3)
  expect_equal(manual_num(res, "KP_ROWS"), 1)
  expect_gt(manual_num(res, "KDS_ROWS"), 5)
  expect_manual_output_match(res, "BIC")
  expect_manual_output_match(res, "Variables added or removed")
  expect_manual_output_match(res, "A weight")
})
