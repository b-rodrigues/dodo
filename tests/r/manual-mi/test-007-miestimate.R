# Manual entry: https://www.stata.com/manuals/mimiestimate.pdf
# Worked examples from [MI] mi estimate (Stata 19) + independent R Rubin/MCE oracle

test_that("mi estimate: Example 1 (mheart1s20 logit + dftable + vartable + mcerror + or + level)", {
  d <- read_dta(manual_data_path("mheart1s20"))
  get_comp <- function(m) rbind(d[d$`_mi_m` == 0 & d$`_mi_miss` == 0, ], d[d$`_mi_m` == m, ])
  fits <- lapply(1:20, function(m) {
    glm(attack ~ smokes + age + bmi + hsgrad + female, family = binomial(), data = get_comp(m))
  })
  Q_list <- lapply(fits, coef)
  U_list <- lapply(fits, vcov)
  # Reorder to Stata order: smokes age bmi hsgrad female _cons
  ord <- c(2, 3, 4, 5, 6, 1)
  Q_s <- lapply(Q_list, function(x) unname(x[ord]))
  U_s <- lapply(U_list, function(x) unname(x[ord, ord]))
  or <- oracle_rubin_combine(Q_s, U_s, nosmall = TRUE)

  # Confirm R oracle matches Stata 19 manual printed numbers
  expect_equal(or$b, c(1.198595, 0.0360159, 0.1039416, 0.1578992, -0.1067433, -5.478143), tolerance = 1e-4)
  expect_equal(or$se, c(0.3578195, 0.0154399, 0.0476136, 0.4049257, 0.4164735, 1.685075), tolerance = 1e-4)
  expect_equal(or$rvi_avg, 0.0312, tolerance = 5e-4)
  expect_equal(or$fmi_max, 0.1355, tolerance = 5e-4)

  # Jackknife MCE oracle
  jk_b <- sapply(1:20, function(drop_i) {
    oracle_rubin_combine(Q_s[-drop_i], U_s[-drop_i], nosmall = TRUE)$b
  })
  mce_b <- apply(jk_b, 1, function(v) sqrt(((20 - 1) / 20) * sum((v - mean(v))^2)))
  expect_equal(mce_b[1], 0.0068541, tolerance = 5e-4)
  expect_equal(mce_b[3], 0.0038014, tolerance = 5e-4)

  res <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, dots: logit attack smokes age bmi hsgrad female",
    "display \"M=\" e(M_mi)",
    "display \"N=\" e(N_mi)",
    "display \"RVIAVG=\" %8.4f e(rvi_avg_mi)",
    "display \"FMIMAX=\" %8.4f e(fmi_max_mi)",
    "display \"DFMIN=\" %10.2f e(df_min_mi)",
    "display \"FMI=\" %8.4f e(F_mi)",
    "display \"PMI=\" %8.4f e(p_mi)",
    "display \"---DFTABLE---\"",
    "mi estimate, dftable",
    "display \"---VARTABLE---\"",
    "mi estimate, vartable nocitable",
    "display \"---MCERROR---\"",
    "mi estimate, mcerror",
    "display \"---OR---\"",
    "mi estimate, or level(90)"
  ), data = "mheart1s20")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multiple-imputation estimates")
  expect_manual_num_approx(res, "M", 20, tol = 0)
  expect_manual_num_approx(res, "N", 154, tol = 0)
  expect_manual_num_approx(res, "RVIAVG", 0.0312, tol = 5e-4)
  expect_manual_num_approx(res, "FMIMAX", 0.1355, tol = 5e-4)
  expect_manual_num_approx(res, "DFMIN", 1060.38, tol = 0.5)
  expect_manual_num_approx(res, "FMI", 3.59, tol = 0.02)
  expect_manual_num_approx(res, "PMI", 0.0030, tol = 5e-4)

  expect_manual_row_approx(res, "^\\s*smokes\\s*\\|", c(1.198595, 0.3578195, 3.35, 0.001, 0.4972789, 1.899911), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*age\\s*\\|", c(0.0360159, 0.0154399, 2.33, 0.020, 0.0057541, 0.0662776), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*bmi\\s*\\|", c(0.1039416, 0.0476136, 2.18, 0.029, 0.010514, 0.1973692), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*_cons\\s*\\|", c(-5.478143, 1.685075, -3.25, 0.001, -8.782394, -2.173892), tol = 1e-3)

  vt <- manual_section(res, "---VARTABLE---", "---MCERROR---")
  expect_manual_row_approx(vt, "^\\s*bmi\\s*\\|", c(0.001964, 0.000289, 0.002267, 0.154545, 0.135487, 0.993271), tol = 1e-4)

  mc <- manual_section(res, "---MCERROR---", "---OR---")
  expect_manual_output_match(mc, "Monte Carlo error estimates")
  expect_manual_output_match(mc, "\\.0068\\d+|\\.0069\\d+")

  or_sec <- manual_section(res, "---OR---")
  expect_manual_row_approx(or_sec, "^\\s*smokes\\s*\\|", c(exp(1.198595)), tol = 1e-3)
})

test_that("mi estimate: Example 2 (mhouses1993s30 ni(5)) and Example 5 (ratio transform)", {
  res <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, ni(5): regress price tax sqft age nfeatures ne custom corner",
    "display \"DFC=\" e(df_c_mi)",
    "display \"DFMIN5=\" %8.2f e(df_min_mi)",
    "display \"F5=\" %8.2f e(F_mi)",
    "display \"DFR5=\" %8.2f e(df_r_mi)",
    "mi estimate (ratio: _b[age]/_b[sqft]): regress price tax sqft age nfeatures ne custom corner",
    "display \"DFR30=\" %8.2f e(df_r_mi)",
    "matrix BQ = e(b_Q_mi)",
    "display \"RATIO=\" %10.5f BQ[1,1]"
  ), data = "mhouses1993s30")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "DFC", 109, tol = 0)
  expect_manual_num_approx(res, "DFMIN5", 48.59, tol = 0.05)
  expect_manual_num_approx(res, "F5", 67.50, tol = 0.05)
  expect_manual_num_approx(res, "DFR5", 103.9, tol = 0.15)
  expect_manual_num_approx(res, "DFR30", 106.5, tol = 0.15)
  expect_manual_num_approx(res, "RATIO", 1.44401, tol = 1e-3)
})

test_that("mi estimate: Example 3 (mdrugtrs25 stcox + hr)", {
  res <- run_manual_example(c(
    "use mdrugtrs25, clear",
    "mi stset studytime, failure(died)",
    "mi estimate, dots: stcox drug age",
    "mi estimate, hr"
  ), data = "mdrugtrs25")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*drug\\s*\\|", c(-2.204572, 0.4589047), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*age\\s*\\|", c(0.1242711, 0.040261), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*drug\\s*\\|", c(0.1102977), tol = 1e-2)
})
