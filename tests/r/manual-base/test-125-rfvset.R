# Stata 19 Base Reference Manual — fvset
# https://www.stata.com/manuals/rfvset.pdf
#
# Example 1 changes the base level of rep78 on auto2.dta:
#   regress mpg i.rep78, baselevels
#   fvset base 2 rep78
#   regress mpg i.rep78, baselevels
#   fvset base none rep78
#   regress mpg i.rep78, noconstant
#
# Example 2 sets foreign to asbalanced and compares margins:
#   regress mpg i.foreign; margins
#   fvset design asbalanced foreign; regress mpg i.foreign; margins
#   fvset report, design(asbalanced)
#   fvset clear foreign

test_that("fvset: manual example 1 base levels and cell-means regression", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "regress mpg i.rep78, baselevels",
      "fvset base 2 rep78",
      "regress mpg i.rep78, baselevels",
      "fvset base none rep78",
      "regress mpg i.rep78, noconstant"
    ),
    data = "auto2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s+=\\s+69")
  expect_manual_output_match(res, "Poor\\s+0\\s+\\(base\\)")
  expect_manual_output_match(res, "Fair\\s+-1\\.875\\s+4\\.181884\\s+-0\\.45\\s+0\\.655\\s+-10\\.22927\\s+6\\.479274")
  expect_manual_output_match(res, "Average\\s+-1\\.566667\\s+3\\.863059\\s+-0\\.41\\s+0\\.686\\s+-9\\.284014\\s+6\\.150681")
  expect_manual_output_match(res, "Good\\s+\\.6666667\\s+3\\.942718\\s+0\\.17\\s+0\\.866\\s+-7\\.209818\\s+8\\.543152")
  expect_manual_output_match(res, "Excellent\\s+6\\.363636\\s+4\\.066234\\s+1\\.56\\s+0\\.123\\s+-1\\.759599\\s+14\\.48687")
  expect_manual_output_match(res, "_cons\\s+21\\s+3\\.740391\\s+5\\.61\\s+0\\.000\\s+13\\.52771\\s+28\\.47229")

  expect_manual_output_match(res, "Poor\\s+1\\.875\\s+4\\.181884\\s+0\\.45\\s+0\\.655\\s+-6\\.479274\\s+10\\.22927")
  expect_manual_output_match(res, "Fair\\s+0\\s+\\(base\\)")
  expect_manual_output_match(res, "Average\\s+\\.3083333\\s+2\\.104836\\s+0\\.15\\s+0\\.884\\s+-3\\.896559\\s+4\\.513226")
  expect_manual_output_match(res, "Good\\s+2\\.541667\\s+2\\.247695\\s+1\\.13\\s+0\\.262\\s+-1\\.948621\\s+7\\.031954")
  expect_manual_output_match(res, "Excellent\\s+8\\.238636\\s+2\\.457918\\s+3\\.35\\s+0\\.001\\s+3\\.32838\\s+13\\.14889")
  expect_manual_output_match(res, "_cons\\s+19\\.125\\s+1\\.870195\\s+10\\.23\\s+0\\.000\\s+15\\.38886\\s+22\\.86114")

  expect_manual_output_match(res, "F\\(5, 64\\)\\s+=\\s+227\\.47")
  expect_manual_output_match(res, "Poor\\s+21\\s+3\\.740391\\s+5\\.61\\s+0\\.000\\s+13\\.52771\\s+28\\.47229")
  expect_manual_output_match(res, "Fair\\s+19\\.125\\s+1\\.870195\\s+10\\.23\\s+0\\.000\\s+15\\.38886\\s+22\\.86114")
  expect_manual_output_match(res, "Average\\s+19\\.43333\\s+\\.9657648\\s+20\\.12\\s+0\\.000\\s+17\\.504\\s+21\\.36267")
  expect_manual_output_match(res, "Good\\s+21\\.66667\\s+1\\.246797\\s+17\\.38\\s+0\\.000\\s+19\\.1759\\s+24\\.15743")
  expect_manual_output_match(res, "Excellent\\s+27\\.36364\\s+1\\.594908\\s+17\\.16\\s+0\\.000\\s+24\\.17744\\s+30\\.54983")
})

test_that("fvset: manual example 2 asbalanced design and margins", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "regress mpg i.foreign",
      "margins",
      "fvset design asbalanced foreign",
      "regress mpg i.foreign",
      "margins",
      "fvset report, design(asbalanced)",
      "fvset clear foreign",
      "regress mpg i.foreign",
      "margins",
      "fvset design asbalanced foreign",
      "margins"
    ),
    data = "auto2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Foreign\\s+4\\.945804\\s+1\\.362162\\s+3\\.63\\s+0\\.001\\s+2\\.230384\\s+7\\.661225")
  expect_manual_output_match(res, "_cons\\s+19\\.82692\\s+\\.7427186\\s+26\\.70\\s+0\\.000\\s+18\\.34634\\s+21\\.30751")

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 74")
  expect_manual_output_match(res, "Model VCE: OLS")
  expect_manual_output_match(res, "Expression: Linear prediction, predict\\(\\)")
  expect_manual_output_match(res, "_cons\\s+21\\.2973\\s+\\.6226014\\s+34\\.21\\s+0\\.000\\s+20\\.05616\\s+22\\.53843")

  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 74")
  expect_manual_output_match(res, "At: foreign\\s+\\(asbalanced\\)")
  expect_manual_output_match(res, "_cons\\s+22\\.29983\\s+\\.6810811\\s+32\\.74\\s+0\\.000\\s+20\\.94211\\s+23\\.65754")

  expect_manual_output_match(res, "Variable\\s+Base\\s+Design")
  expect_manual_output_match(res, "foreign\\s+asbalanced")
  expect_gte(sum(grepl("_cons\\s+21\\.2973", res$lines)), 3L)
})

test_that("fvset: R oracle confirms rep78 means and foreign margins", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto2")))
  rep <- as.integer(d$rep78)
  means <- tapply(as.numeric(d$mpg), rep, mean, na.rm = TRUE)
  expect_equal(as.numeric(means), c(21, 19.125, 19.433333, 21.666667, 27.363636),
               tolerance = 5e-6)

  f <- as.numeric(d$foreign)
  fit <- lm(as.numeric(d$mpg) ~ f)
  expect_equal(unname(coef(fit)), c(19.82692, 4.945804), tolerance = 5e-6)
  expect_equal(mean(as.numeric(d$mpg)), 21.2973, tolerance = 5e-5)
  expect_equal(unname(coef(fit)[1] + 0.5 * coef(fit)[2]), 22.29983,
               tolerance = 5e-6)
})
