# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style notes
# https://www.stata.com/manuals/tablescollectstylenotes.pdf
#
# Example 1: Customizing the font for the table note
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . quietly: collect _r_b: regress bpsystol i.agegrp
#   . collect notes "Data source: NHANES II"
#   . collect layout (colname) (result)
#   . collect style notes, font(, bold)
#   . collect export table1.html
#   (collection default exported to file table1.html)
# Quick-start syntax also documents collect style notes, latex(textbf) and
# collect style notes, clear. Stored results: s(collection).

test_that("collectstylenotes: manual example adds a bold note and exports HTML", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      'collect notes "Data source: NHANES II"',
      "collect layout (colname) (result)",
      "collect style notes, font(, bold)",
      'display "COLL=" s(collection)',
      "collect export table1.html"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Data source: NHANES II")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+0")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+2\\.89081")
  expect_manual_output_match(res, "Intercept\\s+117\\.3466")
  expect_true(file.exists(file.path(res$workdir, "table1.html")))

  if (file.exists(file.path(res$workdir, "table1.html"))) {
    html <- paste(readLines(file.path(res$workdir, "table1.html"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Data source: NHANES II", html, fixed = TRUE))
    expect_true(grepl("bold", html, ignore.case = TRUE))
  }
})

test_that("collectstylenotes: quick start latex macro and clear are applied", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      'collect notes "Data source: NHANES II"',
      "collect layout (colname) (result)",
      "collect style notes, latex(textbf)",
      "collect export table1.tex",
      "collect style notes, clear",
      'display "COLL=" s(collection)'
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_true(file.exists(file.path(res$workdir, "table1.tex")))
  if (file.exists(file.path(res$workdir, "table1.tex"))) {
    tex <- paste(readLines(file.path(res$workdir, "table1.tex"), warn = FALSE), collapse = "\n")
    expect_true(grepl("\\\\textbf\\{Data source: NHANES II\\}", tex))
  }
})

test_that("collectstylenotes: R oracle confirms the age-group regression coefficients", {
  d <- manual_read_df("nhanes2l")
  fit <- summary(lm(bpsystol ~ factor(agegrp), data = d))
  expect_equal(unname(fit$coefficients["factor(agegrp)2", 1]), 2.89081, tolerance = 5e-5)
  expect_equal(unname(fit$coefficients["(Intercept)", 1]), 117.3466, tolerance = 5e-5)
})
