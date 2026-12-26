# Stata 19 Customizable Tables and Collected Results Reference Manual — collect stars
# https://www.stata.com/manuals/tablescollectstars.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect: regress bpsystol bmi i.region age
#   . collect style showbase off
#   . collect layout (colname) (result[_r_b _r_p])
#   Body mass index (BMI)  1.303719  0.000
#   MW                    -.0659707  0.907
#   S                     -.5170085  0.356
#   W                     -.6045511  0.289
#   Age (years)            .5887217  0.000
#   Intercept              69.89029  0.000
#   . collect stars _r_p 0.01 "***" 0.05 "**" 0.1 "*"
#   . collect layout (colname) (result[_r_b stars])
#   . collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*   " 1 "    ", attach(_r_b)
#   . collect stars _r_p 0.01 "***" 0.05 "**" 0.1 "*", attach(_r_b) dimension
#   . collect layout (colname#result[_r_b _r_se]) (stars)
#   . collect stars, shownote
# Stored results: s(value1..5), s(label1..5).

test_that("collectstars: manual example creates stars column, attaches stars, and shows note", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect: regress bpsystol bmi i.region age",
      "collect style showbase off",
      "collect layout (colname) (result[_r_b _r_p])",
      'collect stars _r_p 0.01 "***" 0.05 "**" 0.1 "*"',
      'display "V1=" s(value1)',
      'display "L1=" s(label1)',
      'display "V2=" s(value2)',
      'display "L2=" s(label2)',
      'display "V3=" s(value3)',
      'display "L3=" s(label3)',
      "collect layout (colname) (result[_r_b stars])",
      "collect style header result[stars], level(hide)",
      "collect style cell result[stars], halign(left)",
      "collect preview",
      'collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*   " 1 "    ", attach(_r_b)',
      "collect layout (colname) (result[_r_b])",
      'collect stars _r_p 0.01 "***" 0.05 "**" 0.1 "*", attach(_r_b) dimension',
      "collect layout (colname#result[_r_b _r_se]) (stars)",
      "collect stars, shownote",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.303719\\s+0\\.000")
  expect_manual_output_match(res, "MW\\s+-\\.0659707\\s+0\\.907")
  expect_manual_output_match(res, "S\\s+-\\.5170085\\s+0\\.356")
  expect_manual_output_match(res, "W\\s+-\\.6045511\\s+0\\.289")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.5887217\\s+0\\.000")
  expect_manual_output_match(res, "Intercept\\s+69\\.89029\\s+0\\.000")
  expect_manual_output_match(res, "Coefficient\\s+stars")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.303719\\s+\\*\\*\\*")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.5887217\\s+\\*\\*\\*")
  expect_manual_output_match(res, "Intercept\\s+69\\.89029\\s+\\*\\*\\*")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.303719\\*\\*\\*")
  expect_manual_output_match(res, "MW\\s+-\\.0659707")
  expect_manual_output_match(res, "Coefficient\\s+1\\.303719\\s+\\*\\*\\*")
  expect_manual_output_match(res, "Std\\. error\\s+\\.0395032")
  expect_manual_output_match(res, "Coefficient\\s+-\\.0659707")
  expect_manual_output_match(res, "\\*\\*\\* p<\\.01, \\*\\* p<\\.05, \\* p<\\.1")

  expect_equal(manual_tag(res, "V1"), "0.01")
  expect_equal(manual_tag(res, "L1"), "***")
  expect_equal(manual_tag(res, "V2"), "0.05")
  expect_equal(manual_tag(res, "L2"), "**")
  expect_equal(manual_tag(res, "V3"), "0.1")
  expect_equal(manual_tag(res, "L3"), "*")
})

test_that("collectstars: R oracle reproduces coefficients and p-values", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ bmi + factor(region) + age, data = d))
  tab <- fit$coefficients
  expect_equal(unname(tab[, 1]), c(69.89029, 1.303719, -0.0659707,
                                   -0.5170085, -0.6045511, 0.5887217),
               tolerance = 1e-5)
  expect_equal(unname(tab[, 4]), c(0, 0, 0.907, 0.356, 0.289, 0),
               tolerance = 5e-4)
})
