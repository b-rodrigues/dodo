# Stata 19 Customizable Tables and Collected Results Reference Manual — set tabulate style
# https://www.stata.com/manuals/tablessettabulate_style.pdf
#
# Remarks examples:
#   . collect style save tabstyle.stjson
#   . set tabulate_style tabstyle
#   . display c(tabulate_style)
#   . display c(tabulate_comps)
#   . display c(svy_tab_comps)
# The defaults are tabulate, "tabulate composites", and "svy tabulate composites".

test_that("settabulate_style: save style, set settings, and display match the manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      'display "INITIAL=" c(tabulate_style)',
      "collect style save tabstyle.stjson",
      "set tabulate_style tabstyle",
      'display "SET=" c(tabulate_style)',
      "display c(tabulate_style)",
      'display "COMPS=" c(tabulate_comps)',
      'display "SVYCOMPS=" c(svy_tab_comps)',
      "set tabulate_style tabulate",
      'display "DEFAULT=" c(tabulate_style)',
      "set tabulate comps tabulate composites",
      'display "COMPS2=" c(tabulate_comps)',
      "set svy tab comps svy tabulate composites",
      'display "SVYCOMPS2=" c(svy_tab_comps)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "INITIAL"), "tabulate")
  expect_equal(manual_tag(res, "SET"), "tabstyle")
  expect_true(file.exists(file.path(res$workdir, "tabstyle.stjson")))
  expect_equal(manual_tag(res, "COMPS"), "tabulate composites")
  expect_equal(manual_tag(res, "SVYCOMPS"), "svy tabulate composites")
  expect_equal(manual_tag(res, "DEFAULT"), "tabulate")
  expect_equal(manual_tag(res, "COMPS2"), "tabulate composites")
  expect_equal(manual_tag(res, "SVYCOMPS2"), "svy tabulate composites")
})
