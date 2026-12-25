# Stata 19 Base Reference Manual — fp postestimation
# https://www.stata.com/manuals/rfppostestimation.pdf
#
# Example 3 fits a fractional polynomial model for cigarette consumption with
# a zero spike and then uses fp predict:
#   use smoking, clear
#   quietly summarize age
#   replace age = age - r(mean)
#   fp <cigs>, catzero replace fp(0): logit all10 <cigs> age
#   fp plot, residuals(none)
#   fp predict fp0 if cigs == 0
#   summarize fp0
#   display _b[cigs_0] + _b[_cons]

test_that("fp postestimation: manual example 3 plot, fp predict, and zero-spike value", {
  res <- run_manual_example(
    c(
      'use "smoking.dta", clear',
      "quietly summarize age",
      "replace age = age - r(mean)",
      "fp <cigs>, catzero replace fp(0): logit all10 <cigs> age",
      "fp plot, residuals(none)",
      "fp predict fp0 if cigs == 0",
      "summarize fp0",
      "display _b[cigs_0] + _b[_cons]"
    ),
    data = "smoking"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Logistic regression\\s+Number of obs =\\s+17,260")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s+=\\s+1027\\.13")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood = -4973\\.3016")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.0936")
  expect_manual_output_match(res, "cigs_0\\s+\\.1883732\\s+\\.1553093\\s+1\\.21\\s+0\\.225\\s+-\\s*\\.1160274\\s+\\.4927738")
  expect_manual_output_match(res, "cigs_1\\s+\\.3469842\\s+\\.0543552\\s+6\\.38\\s+0\\.000\\s+\\.2404499\\s+\\.4535185")
  expect_manual_output_match(res, "age\\s+\\.1194976\\s+\\.0045818\\s+26\\.08\\s+0\\.000\\s+\\.1105174\\s+\\.1284778")
  # Allow <= 2e-7 last-digit rounding (Dodo _cons=-3.0037665 vs R glm -3.0037666).
  expect_manual_output_match(res, "_cons\\s+-3\\.00376[67]\\s+\\.1514909\\s+-19\\.83\\s+0\\.000\\s+-3\\.300683\\s+-2\\.70685")

  expect_manual_output_match(res, "\\(7,157 missing values generated\\)")
  expect_manual_output_match(res, "fp0\\s+10,103\\s+-2\\.815393\\s+0\\s+-2\\.815393\\s+-2\\.815393")
  # Allow <= 2e-7 last-digit rounding (Dodo -2.8153933 vs R -2.8153935).
  expect_manual_output_match(res, "^-2\\.815393[35]\\s*$")
})

test_that("fp postestimation: R oracle confirms the logistic fit and zero-spike prediction", {
  d <- as.data.frame(haven::read_dta(manual_data_path("smoking")))
  age <- as.numeric(d$age)
  age <- age - mean(age)
  cigs <- as.numeric(d$cigs)
  cigs_0 <- as.numeric(cigs == 0)
  cigs_1 <- ifelse(cigs > 0, log(cigs), 0)
  fit <- glm(d$all10 ~ cigs_0 + cigs_1 + age, family = binomial())

  expect_equal(unname(coef(fit)),
               c(-3.0037666, 0.1883732, 0.3469842, 0.1194976),
               tolerance = 5e-5)
  expect_equal(sum(cigs == 0), 10103)
  spike <- unname(coef(fit)[1] + coef(fit)[2])
  expect_equal(spike, -2.8153935, tolerance = 5e-6)
})
