# Stata 19 Customizable Tables and Collected Results Reference Manual — collect addtags
# https://www.stata.com/manuals/tablescollectaddtags.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . quietly: collect: regress bpsystol weight i.diabetes i.sex
#   . quietly: collect: regress bpsystol weight diabetes##sex
#   . collect addtags extra[Rsquared], fortags(result[r2])
#   (2 items changed in collection default)
#   . collect addtags extra[N], fortags(result[N])
#   (2 items changed in collection default)
#   . collect recode result r2=_r_b N=_r_b
#   (4 items recoded in collection default)
#   . collect layout (colname extra) (cmdset#result[_r_b _r_se])
# Final styled table:
#   Weight (kg)        0.43  (0.02)  0.43  (0.02)
#   Diabetic          14.34  (1.02) 12.57  (1.54)
#   Female             1.11  (0.47)  0.95  (0.48)
#   Diabetic # Female                3.15  (2.05)
#   Intercept         98.41  (1.24) 98.52  (1.24)
#   R-squared         0.0998          0.1000
#   N                 10349           10349

test_that("collectaddtags: manual example adds tags and produces the expected table", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol weight i.diabetes i.sex",
      "quietly: collect: regress bpsystol weight diabetes##sex",
      "collect addtags extra[Rsquared], fortags(result[r2])",
      'display "K1=" s(k changed)',
      "collect addtags extra[N], fortags(result[N])",
      'display "K2=" s(k changed)',
      "collect recode result r2=_r_b N=_r_b",
      "collect layout (colname extra) (cmdset#result[_r_b _r_se])",
      "collect style use table-reg2-fv1",
      "collect style showbase off",
      'collect label levels extra Rsquared "R-squared"',
      "collect style cell result[_r_b], halign(right) nformat(%6.2f)",
      'collect style cell result[_r_se], halign(left) nformat(%6.2f) sformat("(%s)")',
      "collect style cell extra[Rsquared]#result, halign(right) nformat(%6.4f)",
      "collect style cell extra[N]#result, halign(right) nformat(%4.0f)",
      "collect style cell colname[_cons], border(bottom, pattern(single))",
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "2 items changed in collection default")
  expect_equal(manual_tag(res, "K1"), "2")
  expect_equal(manual_tag(res, "K2"), "2")
  expect_manual_output_match(res, "4 items recoded in collection default")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4340474\\s+\\.0153533\\s+\\.4335342\\s+\\.0153559")
  expect_manual_output_match(res, "Diabetic\\s+14\\.34115\\s+1\\.019611\\s+12\\.57211\\s+1\\.538361")
  expect_manual_output_match(res, "Female\\s+1\\.107633\\s+\\.4710559\\s+\\.9520999\\s+\\.4817911")
  expect_manual_output_match(res, "Diabetic # Female\\s+3\\.146466\\s+2\\.048958")
  expect_manual_output_match(res, "Intercept\\s+98\\.40567\\s+1\\.235476\\s+98\\.5238\\s+1\\.237787")
  expect_manual_output_match(res, "Rsquared\\s+\\.0997888\\s+\\.099994")
  expect_manual_output_match(res, "N\\s+10349\\s+10349")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.43\\s+\\(0\\.02\\)\\s+0\\.43\\s+\\(0\\.02\\)")
  expect_manual_output_match(res, "Diabetic\\s+14\\.34\\s+\\(1\\.02\\)\\s+12\\.57\\s+\\(1\\.54\\)")
  expect_manual_output_match(res, "Female\\s+1\\.11\\s+\\(0\\.47\\)\\s+0\\.95\\s+\\(0\\.48\\)")
  expect_manual_output_match(res, "Diabetic # Female\\s+3\\.15\\s+\\(2\\.05\\)")
  expect_manual_output_match(res, "Intercept\\s+98\\.41\\s+\\(1\\.24\\)\\s+98\\.52\\s+\\(1\\.24\\)")
  expect_manual_output_match(res, "R-squared\\s+0\\.0998\\s+0\\.1000")
  expect_manual_output_match(res, "N\\s+10349\\s+10349")
})

test_that("collectaddtags: R oracle reproduces the two regression fits", {
  d <- manual_read_df("nhanes2l")
  fit1 <- lm(bpsystol ~ weight + factor(diabetes) + factor(sex), data = d)
  fit2 <- lm(bpsystol ~ weight + factor(diabetes) * factor(sex), data = d)
  expect_equal(unname(coef(fit1)[c("weight", "factor(diabetes)1", "factor(sex)2")]),
               c(0.4340474, 14.34115, 1.107633), tolerance = 1e-6)
  expect_equal(unname(coef(fit2)[c("weight", "factor(diabetes)1", "factor(sex)2",
                                   "factor(diabetes)1:factor(sex)2")]),
               c(0.4335342, 12.57211, 0.9520999, 3.146466), tolerance = 1e-6)
  expect_equal(summary(fit1)$r.squared, 0.0997888, tolerance = 5e-7)
  expect_equal(summary(fit2)$r.squared, 0.099994, tolerance = 5e-7)
  expect_equal(nobs(fit1), 10349L)
})
