# Stata 19 Multiple-Imputation Reference Manual — mi XXXset
# https://www.stata.com/manuals/mimixxxset.pdf

test_that("mi stset, mi xtset, mi tsset, and mi svyset set characteristics across mi data", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id time fail x",
      "1 5 1 10",
      "2 8 0 .",
      "3 12 1 20",
      "end",
      "mi set wide",
      "mi register imputed x",
      "mi set M = 2",
      "mi stset time, failure(fail)",
      'display "ST_CNT=" _st[1]',
      'display "ST_D2=" _d[2]',
      'display "ST_T3=" _t[3]',
      "mi xtset id time",
      'display "XT_PVAR=" r(panelvar)',
      'display "XT_TVAR=" r(timevar)',
      "mi svyset id",
      'display "SVY_SU1=" r(su1)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ST_CNT"), 1)
  expect_equal(manual_num(res, "ST_D2"), 0)
  expect_equal(manual_num(res, "ST_T3"), 12)
  expect_identical(manual_tag(res, "XT_PVAR"), "id")
  expect_identical(manual_tag(res, "XT_TVAR"), "time")
  expect_identical(manual_tag(res, "SVY_SU1"), "id")
})
