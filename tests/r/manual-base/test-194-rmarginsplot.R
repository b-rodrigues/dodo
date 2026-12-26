# Stata 19 Base Reference Manual — marginsplot
# https://www.stata.com/manuals/rmarginsplot.pdf
#
#   use "nhanes2.dta"
#   anova bpsystol agegrp##sex
#   margins agegrp
#   marginsplot
#   margins agegrp#sex
#   marginsplot
#   margins r.sex@agegrp
#   marginsplot, yline(0)

test_that("marginsplot: manual example output", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "anova bpsystol agegrp##sex",
      "margins agegrp",
      "marginsplot",
      "graph export profile.svg, replace",
      "margins agegrp#sex",
      "marginsplot",
      "graph export interaction.svg, replace",
      "margins r.sex@agegrp",
      "marginsplot, yline(0)",
      "graph export contrast.svg, replace"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+agegrp\\s*$")
  expect_manual_output_match(res, "Variables that uniquely identify margins:\\s+agegrp\\s+sex\\s*$")
  expect_manual_plot_saved(res, "profile.svg")
  expect_manual_plot_saved(res, "interaction.svg")
  expect_manual_plot_saved(res, "contrast.svg")
})
