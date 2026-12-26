# Stata 19 Customizable Tables and Collected Results Reference Manual — collect unget
# https://www.stata.com/manuals/tablescollectunget.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . quietly: collect: regress bpsystol weight i.diabetes i.sex
#   . collect layout (colname) (result[_r_b _r_se])
#   . collect unget _r_se , fortags(colname[0.diabetes 1.sex])
#   (2 items removed from collection default)
#   . collect get _r_se="(base)", tag(colname[0.diabetes])
#   . collect get _r_se="(base)", tag(colname[1.sex])
#   . collect preview
# Final table prints (base) for the two base-level standard errors.

test_that("collectunget: manual example removes base-level standard errors and replaces them", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol weight i.diabetes i.sex",
      "collect layout (colname) (result[_r_b _r_se])",
      "collect unget _r_se , fortags(colname[0.diabetes 1.sex])",
      'display "K_REMOVED=" s(k removed)',
      'display "COLL=" s(collection)',
      'collect get _r_se="(base)", tag(colname[0.diabetes])',
      'collect get _r_se="(base)", tag(colname[1.sex])',
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4340474\\s+\\.0153533")
  expect_manual_output_match(res, "Not diabetic\\s+0\\s+0")
  expect_manual_output_match(res, "Diabetic\\s+14\\.34115\\s+1\\.019611")
  expect_manual_output_match(res, "Male\\s+0\\s+0")
  expect_manual_output_match(res, "Female\\s+1\\.107633\\s+\\.4710559")
  expect_manual_output_match(res, "Intercept\\s+98\\.40567\\s+1\\.235476")
  expect_manual_output_match(res, "2 items removed from collection default")
  expect_equal(manual_tag(res, "K_REMOVED"), "2")
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Not diabetic\\s+0\\s+\\(base\\)")
  expect_manual_output_match(res, "Male\\s+0\\s+\\(base\\)")
  expect_manual_output_match(res, "Female\\s+1\\.107633\\s+\\.4710559")
})

test_that("collectunget: R oracle reproduces the regression used in the example", {
  d <- manual_read_df("nhanes2l")
  fit <- lm(bpsystol ~ weight + factor(diabetes) + factor(sex), data = d)
  b <- coef(fit)
  expect_equal(unname(b[c("weight", "factor(diabetes)1", "factor(sex)2")]),
               c(0.4340474, 14.34115, 1.107633), tolerance = 1e-6)
  expect_equal(unname(b[["(Intercept)"]]), 98.40567, tolerance = 1e-5)
})
