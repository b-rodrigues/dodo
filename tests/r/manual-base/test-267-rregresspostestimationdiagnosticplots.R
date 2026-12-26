# Stata 19 Base Reference Manual — regresspostestimationdiagnosticplots
# https://www.stata.com/manuals/rregresspostestimationdiagnosticplots.pdf
#
# All offline examples from the manual (Examples 1-7):
#   Example 1 (rvfplot):
#     use "auto.dta", clear
#     regress price weight foreign##c.mpg
#     rvfplot, yline(0)
#   Example 2 (avplot):
#     avplot mpg
#     avplot mpg, mlabel(make)
#   Example 3 (avplots):
#     avplots
#   Example 4 (cprplot):
#     use "auto1.dta", clear
#     regress price mpg weight
#     cprplot mpg, mspline msopts(bands(13))
#   Example 5 (acprplot):
#     use "auto.dta", clear
#     regress price weight foreign##c.mpg
#     acprplot mpg, mspline msopts(bands(13))
#   Example 6 (rvpplot):
#     rvpplot mpg, yline(0)
#   Example 7 (lvr2plot):
#     lvr2plot
#     lvr2plot, mlabel(make) mlabp(0) m(none) mlabsize(small)

read_svg <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  if (!file.exists(path)) {
    return(NULL)
  }
  paste(readLines(path, warn = FALSE), collapse = "\n")
}

expect_svg_contains <- function(svg, pattern, label) {
  expect_true(
    !is.null(svg) && grepl(pattern, svg, perl = TRUE),
    info = paste("SVG missing expected pattern:", label, "->", pattern)
  )
}

count_svg_circles <- function(svg) {
  if (is.null(svg)) {
    return(0L)
  }
  m <- gregexpr("<circle\\b", svg, perl = TRUE)[[1]]
  if (length(m) == 1L && m[[1]] == -1L) 0L else length(m)
}

test_that("regresspostestimationdiagnosticplots: Example 1 (regress + rvfplot)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign##c.mpg",
      'display "E_N=" e(N)',
      'display "E_DF_M=" e(df_m)',
      'display "E_DF_R=" e(df_r)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_F=" e(F)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      "rvfplot, yline(0)",
      "graph export rvfplot.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Stored e() scalars matching printed regression header.
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_DF_M"), 4)
  expect_equal(manual_num(res, "E_DF_R"), 69)
  expect_equal(manual_num(res, "E_MSS"), 350319665, tolerance = 1)
  expect_equal(manual_num(res, "E_RSS"), 284745731, tolerance = 1)
  expect_equal(manual_num(res, "E_F"), 21.22, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2"), 0.5516, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.5256, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 2031.4, tolerance = 0.05)

  # ANOVA table and header lines.
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "F\\(4,\\s*69\\)\\s+=\\s+21\\.22")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.5516")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.5256")
  expect_manual_output_match(res, "Root\\s+MSE\\s+=\\s+2031\\.4")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(350319665, 4, 87579916.3), tol = 0.5, label = "Model SS/df/MS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(284745731, 69, 4126749.72), tol = 0.5, label = "Residual SS/df/MS")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(635065396, 73, 8699525.97), tol = 0.5, label = "Total SS/df/MS")

  # Coefficient table rows (manual p. 2).
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(4.613589, 0.7254961, 6.36, 0.000, 3.166263, 6.060914), tol = 5e-5, label = "weight")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(11240.33, 2751.681, 4.08, 0.000, 5750.878, 16729.78), tol = 0.01, label = "1.foreign")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(263.1875, 110.7961, 2.38, 0.020, 42.15527, 484.2197), tol = 0.01, label = "mpg")
  expect_manual_row_approx(res, "^\\s*(?:Foreign|Foreign#c\\.mpg)\\s+", c(-307.2166, 108.5307, -2.83, 0.006, -523.7294, -90.70368), tol = 0.01, label = "1.foreign#c.mpg")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-14449.58, 4425.72, -3.26, 0.002, -23278.65, -5620.51), tol = 0.01, label = "_cons")

  # SVG structure: axis titles, reference line at y = 0, ticks, and 74 points.
  expect_manual_plot_saved(res, "rvfplot.svg")
  svg <- read_svg(res, "rvfplot.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, "</svg>", "svg closing tag")
  expect_svg_contains(svg, ">Residuals</text>", "y-axis title")
  expect_svg_contains(svg, ">Fitted values</text>", "x-axis title")
  expect_svg_contains(svg, 'data-yline="0"', "yline(0) reference line")
  expect_svg_contains(svg, ">0</text>", "tick 0")
  expect_svg_contains(svg, ">2000</text>", "tick 2000")
  expect_svg_contains(svg, ">6000</text>", "tick 6000")
  expect_svg_contains(svg, ">12000</text>", "tick 12000")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 2 (avplot mpg)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "avplot mpg",
      "graph export avplot_mpg.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "avplot_mpg.svg")
  svg <- read_svg(res, "avplot_mpg.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, "e\\(\\s*price\\s*\\|\\s*X\\s*\\)", "y-axis title")
  expect_svg_contains(svg, "e\\(\\s*mpg\\s*\\|\\s*X\\s*\\)", "x-axis title")
  expect_svg_contains(svg, "coef\\s*=\\s*263\\.187", "slope caption")
  expect_svg_contains(svg, "se\\s*=\\s*110\\.796", "se caption")
  expect_svg_contains(svg, "t\\s*=\\s*2\\.38", "t caption")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 2 variant (avplot mpg, mlabel(make))", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "avplot mpg, mlabel(make)",
      "graph export avplot_mpg_mlabel.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "avplot_mpg_mlabel.svg")
  svg <- read_svg(res, "avplot_mpg_mlabel.svg")
  expect_svg_contains(svg, "Cad\\. Eldorado", "Cad. Eldorado label")
  expect_svg_contains(svg, "Linc\\. Versailles", "Linc. Versailles label")
  expect_svg_contains(svg, "Cad\\. Seville", "Cad. Seville label")
  expect_svg_contains(svg, "Plym\\. Arrow", "Plym. Arrow label")
})

test_that("regresspostestimationdiagnosticplots: Example 3 (avplots)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "avplots",
      "graph export avplots.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "avplots.svg")
  svg <- read_svg(res, "avplots.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, "e\\(\\s*price\\s*\\|\\s*X\\s*\\)", "y-axis title")
  expect_svg_contains(svg, "e\\(\\s*weight\\s*\\|\\s*X\\s*\\)", "weight panel")
  expect_svg_contains(svg, "coef\\s*=\\s*4\\.6135", "weight coef")
  expect_svg_contains(svg, "e\\(\\s*1\\.foreign\\s*\\|\\s*X\\s*\\)", "1.foreign panel")
  expect_svg_contains(svg, "coef\\s*=\\s*11240\\.3", "1.foreign coef")
  expect_svg_contains(svg, "e\\(\\s*mpg\\s*\\|\\s*X\\s*\\)", "mpg panel")
  expect_svg_contains(svg, "coef\\s*=\\s*263\\.187", "mpg coef")
  expect_svg_contains(svg, "e\\(\\s*1\\.foreign#c\\.mpg\\s*\\|\\s*X\\s*\\)", "interaction panel")
  expect_svg_contains(svg, "coef\\s*=\\s*-307\\.216", "interaction coef")
})

test_that("regresspostestimationdiagnosticplots: Example 4 (auto1 regress + cprplot)", {
  res <- run_manual_example(
    c(
      'use "auto1.dta", clear',
      "regress price mpg weight",
      'display "E_N=" e(N)',
      'display "E_F=" e(F)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      "cprplot mpg, mspline msopts(bands(13))",
      "graph export cprplot_mpg.svg, replace"
    ),
    data = c("auto1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Regression output (manual p. 10) passes independently of cprplot.
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_F"), 14.90, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2"), 0.2956, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.2757, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 2510.1, tolerance = 0.05)
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(187716578, 2, 93858289), tol = 0.5, label = "auto1 Model")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(447348818, 71, 6300687.58), tol = 0.5, label = "auto1 Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(635065396, 73, 8699525.97), tol = 0.5, label = "auto1 Total")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-55.9393, 75.24136, -0.74, 0.460, -205.9663, 94.08771), tol = 5e-4, label = "auto1 mpg")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(1.710992, 0.5861682, 2.92, 0.005, 0.5422063, 2.879779), tol = 5e-5, label = "auto1 weight")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2197.9, 3190.768, 0.69, 0.493, -4164.311, 8560.11), tol = 0.05, label = "auto1 _cons")

  expect_manual_plot_saved(res, "cprplot_mpg.svg")
  svg <- read_svg(res, "cprplot_mpg.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, "Component plus residual", "y-axis title")
  expect_svg_contains(svg, "Mileage \\(mpg\\)", "x-axis title")
  expect_svg_contains(svg, "<(polyline|path)\\b", "median spline curve")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 5 (acprplot mpg, mspline msopts(bands(13)))", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "acprplot mpg, mspline msopts(bands(13))",
      "graph export acprplot_mpg.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "acprplot_mpg.svg")
  svg <- read_svg(res, "acprplot_mpg.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, "Augmented component plus residual", "y-axis title")
  expect_svg_contains(svg, "Mileage \\(mpg\\)", "x-axis title")
  expect_svg_contains(svg, "<(polyline|path)\\b", "median spline curve")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 6 (rvpplot mpg, yline(0))", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "rvpplot mpg, yline(0)",
      "graph export rvpplot_mpg.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "rvpplot_mpg.svg")
  svg <- read_svg(res, "rvpplot_mpg.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, ">Residuals</text>", "y-axis title")
  expect_svg_contains(svg, "Mileage \\(mpg\\)", "x-axis title")
  expect_svg_contains(svg, 'data-yline="0"', "yline(0) reference line")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 7 (lvr2plot)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "lvr2plot",
      "graph export lvr2plot.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "lvr2plot.svg")
  svg <- read_svg(res, "lvr2plot.svg")
  expect_svg_contains(svg, "<svg\\b", "svg root")
  expect_svg_contains(svg, ">Leverage</text>", "y-axis title")
  expect_svg_contains(svg, "Normalized residual squared", "x-axis title")
  expect_svg_contains(svg, 'data-yline=', "mean leverage reference line")
  expect_svg_contains(svg, 'data-xline=', "mean normalized residual squared reference line")
  expect_equal(count_svg_circles(svg), 74L)
})

test_that("regresspostestimationdiagnosticplots: Example 7 variant (lvr2plot, mlabel(make))", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly regress price weight foreign##c.mpg",
      "lvr2plot, mlabel(make) mlabp(0) m(none) mlabsize(small)",
      "graph export lvr2plot_mlabel.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "lvr2plot_mlabel.svg")
  svg <- read_svg(res, "lvr2plot_mlabel.svg")
  expect_svg_contains(svg, ">Leverage</text>", "y-axis title")
  expect_svg_contains(svg, "Normalized residual squared", "x-axis title")
  expect_svg_contains(svg, "VW Diesel", "VW Diesel label")
  expect_svg_contains(svg, "Plym\\. Champ", "Plym. Champ label")
  expect_svg_contains(svg, "Plym\\. Arrow", "Plym. Arrow label")
  expect_svg_contains(svg, "Peugeot 604", "Peugeot 604 label")
  expect_svg_contains(svg, "Cad\\. Seville", "Cad. Seville label")
  expect_true(!is.null(svg) && count_svg_circles(svg) == 0L, info = "Expected SVG with no circular markers (m(none))")
})
