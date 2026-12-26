# Stata 19 Customizable Tables and Collected Results Reference Manual — collect use
# https://www.stata.com/manuals/tablescollectuse.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol age
#   . collect layout (colname) (result)
#   . collect style cell, nformat(%5.2f)
#   . collect label levels result _r_b "Coef.", modify
#   . collect save bp
#   (collection default saved to file bp.stjson)
#   . collect clear
#   . collect use bp
#   (collection default read from file bp.stjson)
#   . collect preview
#                     Coef.
#   Age (years)        0.65
#   Intercept         99.86
#   . collect use bp bp
# Stored results: s(current), s(filename).

test_that("collectuse: manual example reads a saved collection from disk", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age",
      "collect layout (colname) (result)",
      "collect style cell, nformat(%5.2f)",
      'collect label levels result _r_b "Coef.", modify',
      "collect save bp",
      'display "SAVE_COLL=" s(collection)',
      'display "SAVE_FILE=" s(filename)',
      "collect clear",
      "collect use bp",
      'display "CUR=" s(current)',
      'display "FILE=" s(filename)',
      "collect preview",
      "collect use bp bp",
      'display "CUR2=" s(current)',
      'display "FILE2=" s(filename)',
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "bp.stjson")))
  expect_equal(manual_tag(res, "SAVE_COLL"), "default")
  expect_true(grepl("bp", manual_tag(res, "SAVE_FILE")))
  expect_equal(manual_tag(res, "CUR"), "default")
  expect_true(grepl("bp", manual_tag(res, "FILE")))
  expect_equal(manual_tag(res, "CUR2"), "bp")
  expect_true(grepl("bp", manual_tag(res, "FILE2")))
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6520775")
  expect_manual_output_match(res, "Intercept\\s+99\\.85603")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.65")
  expect_manual_output_match(res, "Intercept\\s+99\\.86")
  expect_manual_output_match(res, "Coef\\.")
})

test_that("collectuse: R oracle confirms the saved regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit <- lm(bpsystol ~ age, data = d)
  expect_equal(unname(coef(fit)[c("age", "(Intercept)")]),
               c(0.6520775, 99.85603), tolerance = 1e-5)
})
