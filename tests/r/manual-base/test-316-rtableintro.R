# Stata 19 Base Reference Manual — table intro
# https://www.stata.com/manuals/rtableintro.pdf
#
# Covers every runnable offline example from the manual (dataset: nhanes2l.dta):
#   1. table (region) (diabetes)
#   2. table (region) (diabetes), statistic(percent)
#   3. table, statistic(mean age height bmi)
#   4. table () (sex), statistic(mean age height bmi)
#   5. table (colname) (sex result), command(regress bpsystol age weight)
#
# Note: Overview lines `table (var1) (var2) ...` etc. are schematic templates,
# not runnable examples. The `table intro` entry has no Stored results section.

test_that("tableintro: two-way frequency tabulation", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (region) (diabetes)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Diabetes status\\s*$")
  expect_manual_output_match(res, "^\\s*Not diabetic\\s+Diabetic\\s+Total\\s*$")
  expect_manual_output_match(res, "^\\s*Region\\s*$")
  expect_manual_output_match(res, "^\\s*NE\\s+1,997\\s+98\\s+2,095\\s*$")
  expect_manual_output_match(res, "^\\s*MW\\s+2,648\\s+125\\s+2,773\\s*$")
  expect_manual_output_match(res, "^\\s*S\\s+2,692\\s+161\\s+2,853\\s*$")
  expect_manual_output_match(res, "^\\s*W\\s+2,513\\s+115\\s+2,628\\s*$")
  expect_manual_output_match(res, "^\\s*Total\\s+9,850\\s+499\\s+10,349\\s*$")
})

test_that("tableintro: two-way percent tabulation", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (region) (diabetes), statistic(percent)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Diabetes status\\s*$")
  expect_manual_output_match(res, "^\\s*Not diabetic\\s+Diabetic\\s+Total\\s*$")
  expect_manual_output_match(res, "^\\s*Region\\s*$")
  expect_manual_output_match(res, "^\\s*NE\\s+19\\.30\\s+0\\.95\\s+20\\.24\\s*$")
  expect_manual_output_match(res, "^\\s*MW\\s+25\\.59\\s+1\\.21\\s+26\\.79\\s*$")
  expect_manual_output_match(res, "^\\s*S\\s+26\\.01\\s+1\\.56\\s+27\\.57\\s*$")
  expect_manual_output_match(res, "^\\s*W\\s+24\\.28\\s+1\\.11\\s+25\\.39\\s*$")
  expect_manual_output_match(res, "^\\s*Total\\s+95\\.18\\s+4\\.82\\s+100\\.00\\s*$")
})

test_that("tableintro: summary table of overall means", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table, statistic(mean age height bmi)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Age \\(years\\)\\s+47\\.57965\\s*$")
  expect_manual_output_match(res, "^\\s*Height \\(cm\\)\\s+167\\.6509\\s*$")
  expect_manual_output_match(res, "^\\s*Body mass index \\(BMI\\)\\s+25\\.5376\\s*$")
})

test_that("tableintro: summary table of means by sex", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table () (sex), statistic(mean age height bmi)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Sex\\s*$")
  expect_manual_output_match(res, "^\\s*Male\\s+Female\\s+Total\\s*$")
  expect_manual_output_match(res, "^\\s*Age \\(years\\)\\s+47\\.4238\\s+47\\.72057\\s+47\\.57965\\s*$")
  expect_manual_output_match(res, "^\\s*Height \\(cm\\)\\s+174\\.7421\\s+161\\.2393\\s+167\\.6509\\s*$")
  expect_manual_output_match(res, "^\\s*Body mass index \\(BMI\\)\\s+25\\.50999\\s+25\\.56256\\s+25\\.5376\\s*$")
})

test_that("tableintro: command() regression coefficients by sex", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (colname) (sex result), command(regress bpsystol age weight)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Sex\\s*$")
  expect_manual_output_match(res, "^\\s*Male\\s+Female\\s+Total\\s*$")
  # Manual omits the redundant single-result `Coefficient` sub-header row.
  expect_false(
    any(grepl("\\bCoefficient\\b", res$lines)),
    info = paste("Unexpected extra Coefficient sub-header row:\n", res$output)
  )
  expect_manual_output_match(res, "^\\s*Age \\(years\\)\\s+\\.4789361\\s+\\.7735499\\s+\\.6379892\\s*$")
  expect_manual_output_match(res, "^\\s*Weight \\(kg\\)\\s+\\.3346106\\s+\\.4586108\\s+\\.4069041\\s*$")
  expect_manual_output_match(res, "^\\s*Intercept\\s+84\\.08037\\s+61\\.70456\\s+71\\.27096\\s*$")
})

test_that("tableintro: R oracle reproduces tabulations, means, and regressions", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))

  tab <- table(d$region, d$diabetes)
  expect_equal(unname(as.numeric(tab)), c(1997, 2648, 2692, 2513, 98, 125, 161, 115))
  expect_equal(sum(tab), 10349)

  pct <- 100 * prop.table(tab)
  expect_equal(round(unname(pct[1, ]), 2), c(19.30, 0.95))
  expect_equal(round(unname(colSums(pct)), 2), c(95.18, 4.82))

  expect_equal(round(mean(d$age, na.rm = TRUE), 5), 47.57965)
  expect_equal(round(mean(d$height, na.rm = TRUE), 4), 167.6509)
  expect_equal(round(mean(d$bmi, na.rm = TRUE), 4), 25.5376)

  age_by_sex <- unname(as.numeric(tapply(d$age, d$sex, mean, na.rm = TRUE)))
  expect_equal(round(age_by_sex, c(4, 5)), c(47.4238, 47.72057))
  expect_equal(round(age_by_sex, 4), c(47.4238, 47.7206))

  b_m <- coef(lm(bpsystol ~ age + weight, data = d[d$sex == 1, ]))
  b_f <- coef(lm(bpsystol ~ age + weight, data = d[d$sex == 2, ]))
  b_t <- coef(lm(bpsystol ~ age + weight, data = d))
  expect_equal(round(unname(b_m), c(5, 7, 7)), c(84.08037, 0.4789361, 0.3346106))
  expect_equal(round(unname(b_f), c(5, 7, 7)), c(61.70456, 0.7735499, 0.4586108))
  expect_equal(round(unname(b_t), c(5, 7, 7)), c(71.27096, 0.6379892, 0.4069041))
})
