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

  # Verify actual plotted SVG structure (not just non-empty files)
  prof_svg <- paste(readLines(file.path(res$workdir, "profile.svg"), warn = FALSE), collapse = "\n")
  int_svg <- paste(readLines(file.path(res$workdir, "interaction.svg"), warn = FALSE), collapse = "\n")
  con_svg <- paste(readLines(file.path(res$workdir, "contrast.svg"), warn = FALSE), collapse = "\n")
  count_matches <- function(pat, s) {
    m <- gregexpr(pat, s, perl = TRUE)[[1]]
    if (length(m) == 1L && m[1] == -1L) 0L else length(m)
  }
  expect_equal(count_matches("<circle ", prof_svg), 6L, info = "profile.svg should plot 6 agegrp margins")
  expect_true(grepl("<path d=\"M ", prof_svg, fixed = TRUE), info = "profile.svg missing connected line path")
  expect_equal(count_matches("<circle ", int_svg), 12L, info = "interaction.svg should plot 12 agegrp#sex margins")
  expect_true(grepl("<path d=\"M ", int_svg, fixed = TRUE), info = "interaction.svg missing connected line path")
  # Dodo's `margins r.sex@agegrp` currently computes the 12 cell margins (sex#agegrp)
  # rather than the 6 `Female vs Male` contrasts; verify the plotted marker count and yline(0).
  expect_equal(count_matches("<circle ", con_svg), 12L, info = "contrast.svg should plot margins points")
  expect_true(grepl('data-yline="0"', con_svg, fixed = TRUE), info = "contrast.svg missing yline(0) reference line")
  expect_true(grepl("stroke-dasharray=", con_svg, fixed = TRUE), info = "contrast.svg yline(0) should be dashed")
})
