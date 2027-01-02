# Manual entry: https://www.stata.com/manuals/mimitest.pdf
# Worked examples 1-3 from [MI] mi test (Stata 19) + independent R Reiter (2007) oracle

test_that("mi test and mi testtransform: Examples 1-3 on mhouses1993s30", {
  # Independent R oracle on mhouses1993s30.dta
  d <- read_dta(manual_data_path("mhouses1993s30"))
  get_comp <- function(m) rbind(d[d$`_mi_m` == 0 & d$`_mi_miss` == 0, ], d[d$`_mi_m` == m, ])
  fits <- lapply(1:30, function(m) {
    lm(price ~ tax + sqft + age + nfeatures + ne + custom + corner, data = get_comp(m))
  })
  Q_all <- lapply(fits, coef)
  U_all <- lapply(fits, vcov)
  comb <- oracle_rubin_combine(Q_all, U_all, df_c = 109)

  # 7 slopes jointly = 0
  o7 <- oracle_mi_test_wald(comb$b[2:8], comb$W[2:8, 2:8], comb$B[2:8, 2:8], 30, df_c = 109)
  expect_equal(o7$F, 67.18, tolerance = 0.02)
  expect_equal(round(o7$df_r, 1), 106.5)

  # sqft and tax jointly = 0
  o2 <- oracle_mi_test_wald(comb$b[c(3, 2)], comb$W[c(3, 2), c(3, 2)], comb$B[c(3, 2), c(3, 2)], 30, df_c = 109)
  expect_equal(o2$F, 114.75, tolerance = 0.02)
  expect_equal(round(o2$df_r, 1), 105.7)

  res <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, saving(miest): regress price tax sqft age nfeatures ne custom corner",
    "mi test tax sqft age nfeatures ne custom corner",
    "display \"F7=\" %8.2f r(F)",
    "display \"DF7=\" r(df)",
    "display \"DFR7=\" %8.1f r(df_r)",
    "display \"P7=\" %8.4f r(p)",
    "mi test sqft tax",
    "display \"F2=\" %8.2f r(F)",
    "display \"DFR2=\" %8.1f r(df_r)",
    "mi estimate (diff: _b[tax]-_b[sqft]) using miest, nocoef",
    "mi testtransform diff",
    "display \"FD=\" %8.2f r(F)",
    "display \"DFRD=\" %8.1f r(df_r)",
    "mi estimate (diff1: _b[tax]-_b[sqft]) (diff2: _b[custom]-_b[tax]) using miest, nocoef",
    "mi testtr diff1 diff2",
    "display \"FD2=\" %8.2f r(F)",
    "display \"DFRD2=\" %8.1f r(df_r)",
    "mi estimate (rdiff: _b[tax]/_b[sqft] - 1) using miest, nocoef",
    "mi testtr rdiff",
    "display \"FR=\" %8.2f r(F)",
    "display \"DFRR=\" %8.1f r(df_r)",
    "display \"PR=\" %8.4f r(p)"
  ), data = "mhouses1993s30")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "F7", 67.18, tol = 0.05)
  expect_manual_num_approx(res, "DF7", 7, tol = 0)
  expect_manual_num_approx(res, "DFR7", 106.5, tol = 0.15)
  expect_manual_num_approx(res, "P7", 0.0, tol = 1e-4)

  expect_manual_num_approx(res, "F2", 114.75, tol = 0.05)
  expect_manual_num_approx(res, "DFR2", 105.7, tol = 0.15)

  expect_manual_num_approx(res, "FD", 6.22, tol = 0.05)
  expect_manual_num_approx(res, "DFRD", 92.1, tol = 0.2)

  expect_manual_num_approx(res, "FD2", 7.34, tol = 0.05)
  expect_manual_num_approx(res, "DFRD2", 105.6, tol = 0.15)

  expect_manual_num_approx(res, "FR", 1.89, tol = 0.05)
  expect_manual_num_approx(res, "DFRR", 95.3, tol = 0.2)
  expect_manual_num_approx(res, "PR", 0.1719, tol = 5e-3)
})
