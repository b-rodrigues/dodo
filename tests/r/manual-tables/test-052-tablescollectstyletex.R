# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style tex
# https://www.stata.com/manuals/tablescollectstyletex.pdf
#
# Quick-start syntax:
#   . collect style tex, nocentering
#   . collect style tex
# Stored results: s(collection). collect query tex stores s(centering) and
# s(begintable).

test_that("collectstyletex: manual quick start sets and clears centering", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect style tex, nocentering",
      'display "COLL=" s(collection)',
      "collect query tex",
      'display "CENTER=" s(centering)',
      'display "BEGINTABLE=" s(begintable)',
      "collect export table1.tex",
      "collect style tex",
      'display "COLL2=" s(collection)',
      "collect query tex",
      'display "CENTER2=" s(centering)',
      'display "BEGINTABLE2=" s(begintable)',
      "collect export table2.tex"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "COLL2"), "default")
  expect_equal(tolower(manual_tag(res, "CENTER")), "false")
  expect_equal(tolower(manual_tag(res, "BEGINTABLE")), "true")
  expect_equal(tolower(manual_tag(res, "CENTER2")), "true")
  expect_equal(tolower(manual_tag(res, "BEGINTABLE2")), "true")

  expect_true(file.exists(file.path(res$workdir, "table1.tex")))
  expect_true(file.exists(file.path(res$workdir, "table2.tex")))
  if (file.exists(file.path(res$workdir, "table1.tex"))) {
    tex1 <- paste(readLines(file.path(res$workdir, "table1.tex"), warn = FALSE), collapse = "\n")
    expect_false(grepl("\\centering", tex1))
  }
  if (file.exists(file.path(res$workdir, "table2.tex"))) {
    tex2 <- paste(readLines(file.path(res$workdir, "table2.tex"), warn = FALSE), collapse = "\n")
    expect_true(grepl("\\centering", tex2))
  }
})
