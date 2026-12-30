# Stata 19 Multivariate Statistics Reference Manual — mvprocrustespostestimation
# https://www.stata.com/manuals/mvprocrustespostestimation.pdf
# Commands extracted faithfully from the manual examples (10 commands).

test_that("MV manual mvprocrustespostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"speed_survey.dta\"",
      "procrustes (survey_x survey_y) (speed_x speed_y)",
      "predict fitted_x fitted_y",
      "predict q, q",
      "list name survey_x survey_y fitted_x fitted_y q, sep(0) noobs",
      "procoverlay",
      "procoverlay, target(mlabel(name)) source(nolabel) autoaspect title(Historic map of 20 towns and villages in Worcestershire, span) subtitle(Overlaid with actual positions) legend(label(1 Historic map) label(2 Actual position))",
      "estat summarize",
      "estat compare",
      "estat mvreg"
    ),
    data = c("speed_survey")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

