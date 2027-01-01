# Manual entry: https://www.stata.com/manuals/mimipredict.pdf
# Worked examples 1-5 from [MI] mi predict / mi predictnl (Stata 19)

test_that("mi predict & mi predictnl: Examples 1 & 2 on mhouses1993s30", {
  res <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, saving(miest): regress price tax sqft age nfeatures ne custom corner",
    "mi predict xb_mi using miest",
    "mi predict stdp_mi using miest, stdp",
    "mi predictnl xb1_mi = predict(xb) using miest, ci(cil_mi ciu_mi) fmi(fmi) df(df_mi)",
    "mi xeq 0: summarize price xb_mi stdp_mi xb1_mi",
    "display \"XB_MEAN=\" %10.3f r(mean)",
    "save pred1.dta, replace",
    "mi convert flong, clear",
    "mi estimate, esample(touse): regress price tax sqft age nfeatures ne custom corner",
    "mi predict xb_mi_all using miest, esample(touse) storecompleted",
    "save pred2.dta, replace"
  ), data = "mhouses1993s30")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option xb assumed; linear prediction\\)")

  d1 <- read_dta(file.path(res$workdir, "pred1.dta"))
  m0 <- d1[d1$`_mi_m` == 0, ]
  expect_equal(mean(m0$xb_mi), 1062.735, tolerance = 1e-2)
  expect_equal(sd(m0$xb_mi), 344.2862, tolerance = 1e-2)
  expect_equal(min(m0$xb_mi), 523.0295, tolerance = 1e-2)
  expect_equal(max(m0$xb_mi), 2042.396, tolerance = 1e-2)
  expect_equal(m0$xb_mi, m0$xb1_mi, tolerance = 1e-4)
  expect_true(all(is.finite(m0$stdp_mi) & m0$stdp_mi > 0))
  expect_true(all(m0$cil_mi < m0$xb1_mi & m0$xb1_mi < m0$ciu_mi))
  expect_true(all(is.finite(m0$df_mi) & m0$df_mi > 0))

  d2 <- read_dta(file.path(res$workdir, "pred2.dta"))
  expect_equal(mean(d2$xb_mi_all[d2$`_mi_m` == 0]), 1062.735, tolerance = 1e-2)
  expect_equal(mean(d2$xb_mi_all[d2$`_mi_m` == 1]), 1062.735, tolerance = 1e-2)
  expect_equal(sd(d2$xb_mi_all[d2$`_mi_m` == 1]), 346.1095, tolerance = 0.05)
})

test_that("mi predict & mi predictnl: Example 3 (mheart1s20 logit probabilities)", {
  res <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, saving(miest, replace): logit attack smokes age bmi hsgrad female",
    "mi predict xb_mi using miest",
    "quietly mi xeq: generate phat = invlogit(xb_mi)",
    "mi predictnl phat_mi = predict(pr) using miest",
    "save pred3.dta, replace"
  ), data = "mheart1s20")

  expect_equal(res$status, 0L, info = res$output)
  d3 <- read_dta(file.path(res$workdir, "pred3.dta"))
  m0 <- d3[d3$`_mi_m` == 0, ]
  expect_equal(mean(m0$phat), 0.4478198, tolerance = 1e-3)
  expect_equal(mean(m0$phat_mi), 0.4480519, tolerance = 1e-3)
  expect_equal(min(m0$phat), 0.1410432, tolerance = 1e-3)
  expect_equal(max(m0$phat), 0.8923041, tolerance = 1e-3)
})
