# Stata 19 Meta-Analysis Reference Manual — estat group
# https://www.stata.com/manuals/metaestatgroup.pdf

test_that("estat group after meta meregress and meta multilevel", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "quietly meta meregress stdmdiff || district: || school:, essevariable(se)",
      'display "GRP_ME"',
      "estat group",
      "quietly meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'display "GRP_ML"',
      "estat group"
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  for (sec in list(manual_section(res, "GRP_ME", "GRP_ML"), manual_section(res, "GRP_ML"))) {
    expect_manual_row_approx(sec, "^\\s*district\\s+", c(11, 3, 5.1, 11), tol = 0.1)
    expect_manual_row_approx(sec, "^\\s*school\\s+", c(56, 1, 1.0, 1), tol = 0.1)
  }
})
