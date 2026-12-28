# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style use
# https://www.stata.com/manuals/tablescollectstyleuse.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol age
#   . collect style cell, nformat(%5.2f)
#   . collect style _cons last
#   . collect layout (colname) (result)
#   . collect style save myreg, replace
#   (style from default saved to file myreg.stjson)
#   . collect create logit
#   . quietly: collect _r_b: logit highbp age
#   . collect style _cons first
#   . collect layout (result) (colname)
#   . collect style use myreg.stjson, replace layout
#   . collect preview
# Prints Age (years) 0.05 and Intercept -2.62.
# Stored results: s(collection), s(filename).

test_that("collectstyleuse: manual example applies saved style and layout to a new collection", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age",
      "collect style cell, nformat(%5.2f)",
      "collect style _cons last",
      "collect layout (colname) (result)",
      "collect style save myreg, replace",
      "collect create logit",
      "quietly: collect _r_b: logit highbp age",
      "collect style _cons first",
      "collect layout (result) (colname)",
      "collect style use myreg.stjson, replace layout",
      'display "COLL=" s(collection)',
      'display "FILE=" s(filename)',
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "myreg.stjson")))
  expect_equal(manual_tag(res, "COLL"), "logit")
  expect_true(grepl("myreg", manual_tag(res, "FILE")))
  expect_manual_output_match(res, "style from default saved to file myreg\\.stjson")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.65")
  expect_manual_output_match(res, "Intercept\\s+99\\.86")
  expect_manual_output_match(res, "Intercept\\s+Age \\(years\\)")
  expect_manual_output_match(res, "Coefficient\\s+-2\\.615888\\s+\\.0472671")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.05")
  expect_manual_output_match(res, "Intercept\\s+-2\\.62")
})

test_that("collectstyleuse: R oracle confirms the linear and logistic coefficients", {
  d <- manual_read_df("nhanes2")
  lin <- summary(lm(bpsystol ~ age, data = d))
  expect_equal(unname(lin$coefficients["age", 1]), 0.6520775, tolerance = 1e-6)
  expect_equal(unname(lin$coefficients["(Intercept)", 1]), 99.85603, tolerance = 1e-5)
  logit <- summary(glm(highbp ~ age, family = binomial, data = d))
  expect_equal(unname(logit$coefficients["age", 1]), 0.0472671, tolerance = 1e-5)
  expect_equal(unname(logit$coefficients["(Intercept)", 1]), -2.615888, tolerance = 5e-4)
})
