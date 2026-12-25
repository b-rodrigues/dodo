# Stata 19 Base Reference Manual — anova postestimation
# https://www.stata.com/manuals/ranovapostestimation.pdf
#
# The entry's first example uses the byssinosis dataset, which is not present in
# the repository. Examples 5–7 use the systolic dataset whose 58 observations are
# printed in Example 4 of [R] anova; this test reconstructs that dataset and runs
# the Example 6/7 `test` calls:
#   anova systolic drug disease drug#disease
#   test drug
#   test 3.drug = 4.drug
#
# Manual Example 5/6 ANOVA table:
#   N 58, R-squared 0.4560, Adj R-squared 0.3259, Root MSE 10.5096
#   Model: 4259.3385 (df 11) MS 387.21259 F 3.51 Prob>F 0.0013
#   drug: 2997.4719 (df 3) MS 999.15729 F 9.05 Prob>F 0.0001
#   disease: 415.87305 (df 2) MS 207.93652 F 1.88 Prob>F 0.1637
#   drug#disease: 707.26626 (df 6) MS 117.87771 F 1.07 Prob>F 0.3958
#   Residual: 5080.8167 (df 46) MS 110.45254
#   Total: 9340.1552 (df 57) MS 163.86237
# Manual Example 6 `test drug`:
#   drug 2997.4719 (df 3) MS 999.15729 F 9.05 Prob>F 0.0001; Residual 5080.8167 (df 46)
# Manual Example 7 `test 3.drug = 4.drug`:
#   (1) 3.drug - 4.drug = 0; F(1, 46) = 0.13; Prob > F = 0.7234

manual_systolic_df <- function() {
  data.frame(
    drug = c(
      rep(1, 6), rep(1, 4), rep(1, 5),
      rep(2, 5), rep(2, 4), rep(2, 6),
      rep(3, 3), rep(3, 5), rep(3, 4),
      rep(4, 5), rep(4, 6), rep(4, 5)
    ),
    disease = c(
      rep(1, 6), rep(2, 4), rep(3, 5),
      rep(1, 5), rep(2, 4), rep(3, 6),
      rep(1, 3), rep(2, 5), rep(3, 4),
      rep(1, 5), rep(2, 6), rep(3, 5)
    ),
    systolic = c(
      42, 44, 36, 13, 19, 22, 33, 26, 33, 21, 31, -3, 25, 25, 24,
      28, 23, 34, 42, 13, 34, 33, 31, 36, 3, 26, 28, 32, 4, 16,
      1, 29, 19, 11, 9, 7, 1, -6, 21, 1, 9, 3,
      24, 9, 22, -2, 15, 27, 12, 12, -5, 16, 15, 22, 7, 25, 5, 12
    )
  )
}

test_that("anova postestimation: manual examples 5-7 test drug and 3.drug = 4.drug", {
  res <- run_do_string(
    c(
      'use "systolic.dta", clear',
      "anova systolic drug disease drug#disease",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      "test drug",
      'display "T_DRUG_F=" r(F)',
      'display "T_DRUG_P=" r(p)',
      "test 3.drug = 4.drug",
      'display "T_CMP_F=" r(F)',
      'display "T_CMP_P=" r(p)'
    ),
    input_df = manual_systolic_df(),
    input_name = "systolic.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # ANOVA table from Example 5/6.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*58")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.4560")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.3259")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*10\\.5096")
  expect_manual_output_match(res, "drug\\s+2997\\.4719\\s+3\\s+999\\.15729\\s+9\\.05\\s+0\\.0001")
  expect_manual_output_match(res, "disease\\s+415\\.87305\\s+2\\s+207\\.93652\\s+1\\.88\\s+0\\.1637")
  expect_manual_output_match(res, "drug#disease\\s+707\\.26626\\s+6\\s+117\\.87771\\s+1\\.07\\s+0\\.3958")
  expect_manual_output_match(res, "Residual\\s+5080\\.8167\\s+46\\s+110\\.45254")
  expect_manual_output_match(res, "Total\\s+9340\\.1552\\s+57\\s+163\\.86237")

  # Example 6 `test drug`.
  expect_manual_output_match(res, "drug\\s+2997\\.4719\\s+3\\s+999\\.15729\\s+9\\.05\\s+0\\.0001\\s*")
  expect_equal(manual_num(res, "T_DRUG_F"), 9.05, tolerance = 5e-3)
  expect_equal(manual_num(res, "T_DRUG_P"), 0.0001, tolerance = 1e-4)

  # Example 7 `test 3.drug = 4.drug`.
  expect_manual_output_match(res, "3\\.drug\\s*-\\s*4\\.drug\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*46\\)\\s*=\\s*0\\.13")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.7234")
  expect_equal(manual_num(res, "T_CMP_F"), 0.13, tolerance = 5e-3)
  expect_equal(manual_num(res, "T_CMP_P"), 0.7234, tolerance = 5e-5)

  # Stored e() scalars from the anova fit.
  expect_equal(manual_num(res, "E_N"), 58)
  expect_equal(manual_num(res, "E_DFM"), 11)
  expect_equal(manual_num(res, "E_DFR"), 46)
  expect_equal(manual_num(res, "E_MSS"), 4259.3385, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RSS"), 5080.8167, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2"), 0.4560, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2A"), 0.3259, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 10.5096, tolerance = 1e-4)
})

test_that("anova postestimation: R oracle reproduces Type III ANOVA and tests", {
  d <- manual_systolic_df()
  expect_equal(nrow(d), 58)
  expect_equal(mean(d$drug), 2.5)
  expect_equal(mean(d$disease), 2.017241, tolerance = 1e-6)
  expect_equal(mean(d$systolic), 18.87931, tolerance = 1e-5)
  expect_equal(sd(d$systolic), 12.80087, tolerance = 1e-5)
  expect_equal(min(d$systolic), -6)
  expect_equal(max(d$systolic), 44)

  # Fit with sum-to-zero contrasts so drop1() tests match Stata's partial
  # (Type III) sums of squares for the unbalanced factorial design.
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old), add = TRUE)
  fit <- lm(systolic ~ factor(drug) * factor(disease), data = d)
  drops <- drop1(fit, . ~ ., test = "F")

  expect_equal(drops["factor(drug)", "Df"], 3)
  expect_equal(drops["factor(drug)", "Sum of Sq"], 2997.4719, tolerance = 1e-3)
  expect_equal(drops["factor(drug)", "F value"], 9.05, tolerance = 5e-3)
  expect_equal(drops["factor(drug)", "Pr(>F)"], 0.0001, tolerance = 1e-4)

  expect_equal(drops["factor(disease)", "Df"], 2)
  expect_equal(drops["factor(disease)", "Sum of Sq"], 415.87305, tolerance = 1e-3)
  expect_equal(drops["factor(disease)", "F value"], 1.88, tolerance = 5e-3)
  expect_equal(drops["factor(disease)", "Pr(>F)"], 0.1637, tolerance = 1e-4)

  inter <- "factor(drug):factor(disease)"
  expect_equal(drops[inter, "Df"], 6)
  expect_equal(drops[inter, "Sum of Sq"], 707.26626, tolerance = 1e-3)
  expect_equal(drops[inter, "F value"], 1.07, tolerance = 5e-3)
  expect_equal(drops[inter, "Pr(>F)"], 0.3958, tolerance = 1e-4)

  expect_equal(sum(resid(fit)^2), 5080.8167, tolerance = 1e-2)
  expect_equal(summary(fit)$r.squared, 0.4560, tolerance = 1e-4)
  expect_equal(summary(fit)$adj.r.squared, 0.3259, tolerance = 1e-4)
  expect_equal(summary(fit)$sigma, 10.5096, tolerance = 1e-4)

  # Example 7 linear hypothesis: coefficient on 3.drug equals 4.drug.
  # Refit with treatment contrasts to read the dummy difference directly; the
  # on.exit above restores the caller's original contrast settings afterward.
  options(contrasts = c("contr.treatment", "contr.poly"))
  fit_tr <- lm(systolic ~ factor(drug) * factor(disease), data = d)
  b <- coef(fit_tr)
  V <- vcov(fit_tr)
  L <- stats::setNames(rep(0, length(b)), names(b))
  L["factor(drug)3"] <- 1
  L["factor(drug)4"] <- -1
  est <- sum(L * b)
  se <- sqrt(as.numeric(L %*% V %*% L))
  Fstat <- (est / se)^2
  pval <- pf(Fstat, 1, df.residual(fit_tr), lower.tail = FALSE)
  expect_equal(Fstat, 0.13, tolerance = 5e-3)
  expect_equal(pval, 0.7234, tolerance = 5e-5)
})
