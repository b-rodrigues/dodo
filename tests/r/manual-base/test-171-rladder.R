# Stata 19 Base Reference Manual — ladder
# https://www.stata.com/manuals/rladder.pdf
#
# Example 1 ladder of powers for auto mpg:
#   ladder mpg
# Example 2 ladder and graphical gladder/qladder for citytemp tempjuly:
#   use citytemp; ladder tempjuly
#   gladder mpg, fraction
#   gladder tempjuly, l1title("") ylabel(none) xlabel(none)
#   qladder tempjuly, ylabel(none) xlabel(none)

test_that("ladder: manual example 1 transformation test table for auto mpg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "ladder mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Transformation\\s+Formula\\s+chi2\\(2\\)\\s+Prob > chi2")
  expect_manual_output_match(res, "Cubic\\s+mpg\\^3\\s+43\\.59\\s+0\\.000")
  expect_manual_output_match(res, "Square\\s+mpg\\^2\\s+27\\.03\\s+0\\.000")
  expect_manual_output_match(res, "Identity\\s+mpg\\s+10\\.95\\s+0\\.004")
  expect_manual_output_match(res, "Square root\\s+sqrt\\(mpg\\)\\s+4\\.94\\s+0\\.084")
  expect_manual_output_match(res, "Log\\s+log\\(mpg\\)\\s+0\\.87\\s+0\\.647")
  expect_manual_output_match(res, "1/\\(Square root\\)\\s+1/sqrt\\(mpg\\)\\s+0\\.20\\s+0\\.905")
  expect_manual_output_match(res, "Inverse\\s+1/mpg\\s+2\\.36\\s+0\\.307")
  expect_manual_output_match(res, "1/Square\\s+1/\\(mpg\\^2\\)\\s+11\\.99\\s+0\\.002")
  expect_manual_output_match(res, "1/Cubic\\s+1/\\(mpg\\^3\\)\\s+24\\.30\\s+0\\.000")
})

test_that("ladder: manual example 2 city temperature transformations and graph commands", {
  res <- run_manual_example(
    c(
      'use "citytemp.dta", clear',
      "ladder tempjuly",
      "gladder tempjuly, l1title(\"\") ylabel(none) xlabel(none)",
      "qladder tempjuly, ylabel(none) xlabel(none)"
    ),
    data = "citytemp"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic\\s+tempjuly\\^3\\s+47\\.49\\s+0\\.000")
  expect_manual_output_match(res, "Square\\s+tempjuly\\^2\\s+19\\.70\\s+0\\.000")
  expect_manual_output_match(res, "Identity\\s+tempjuly\\s+3\\.83\\s+0\\.147")
  expect_manual_output_match(res, "Square root\\s+sqrt\\(tempjuly\\)\\s+1\\.83\\s+0\\.400")
  expect_manual_output_match(res, "Log\\s+log\\(tempjuly\\)\\s+5\\.40\\s+0\\.067")
  expect_manual_output_match(res, "1/\\(Square root\\)\\s+1/sqrt\\(tempjuly\\)\\s+13\\.72\\s+0\\.001")
  expect_manual_output_match(res, "Inverse\\s+1/tempjuly\\s+26\\.36\\s+0\\.000")
  expect_manual_output_match(res, "1/Square\\s+1/\\(tempjuly\\^2\\)\\s+64\\.44\\s+0\\.000")
  expect_manual_output_match(res, "1/Cubic\\s+1/\\(tempjuly\\^3\\)\\s+116\\.16\\s+0\\.000")
})

test_that("ladder: R oracle validates chi2(2) p-value relation and sample moments", {
  auto <- as.data.frame(manual_auto_df())
  expect_equal(nrow(auto), 74)
  expect_equal(mean(auto$mpg), 21.2973, tolerance = 5e-6)
  expect_equal(sd(auto$mpg), 5.785503, tolerance = 5e-6)

  # ladder reports chi2(2) normality tests; for 2 df, p = exp(-chi2/2).
  auto_chi <- c(43.59, 27.03, 10.95, 4.94, 0.87, 0.20, 2.36, 11.99, 24.30)
  auto_p <- c(0.000, 0.000, 0.004, 0.084, 0.647, 0.905, 0.307, 0.002, 0.000)
  expect_true(all(abs(exp(-auto_chi / 2) - auto_p) < 0.001))

  city <- as.data.frame(haven::read_dta(manual_data_path("citytemp")))
  expect_equal(nrow(city), 956)
  expect_equal(sum(!is.na(city$tempjuly)), 954)
  city_chi <- c(47.49, 19.70, 3.83, 1.83, 5.40, 13.72, 26.36, 64.44, 116.16)
  city_p <- c(0.000, 0.000, 0.147, 0.400, 0.067, 0.001, 0.000, 0.000, 0.000)
  expect_true(all(abs(exp(-city_chi / 2) - city_p) < 0.001))
})

test_that("ladder: manual example 2 gladder mpg with fraction SVG output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gladder mpg, fraction",
      "graph export gladder_mpg.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "gladder_mpg.svg")

  svg_path <- file.path(res$workdir, "gladder_mpg.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg\\b", svg), info = "gladder_mpg.svg missing <svg> root")
    expect_true(grepl("</svg>", svg, fixed = TRUE), info = "gladder_mpg.svg missing closing </svg>")
    expect_true(grepl("Fraction", svg, fixed = TRUE), info = "gladder_mpg.svg missing Fraction y-axis label")
    expect_true(grepl("Mileage (mpg)", svg, fixed = TRUE), info = "gladder_mpg.svg missing x-axis title 'Mileage (mpg)'")
    expect_true(
      grepl("Histograms by transformation", svg, fixed = TRUE),
      info = "gladder_mpg.svg missing manual caption 'Histograms by transformation'"
    )

    panels <- c(
      "Cubic", "Square", "Identity",
      "Square root", "Log", "1/Square root",
      "Inverse", "1/Square", "1/Cubic"
    )
    for (panel in panels) {
      expect_true(
        grepl(panel, svg, fixed = TRUE),
        info = paste("gladder_mpg.svg missing transformation panel title:", panel)
      )
    }

    # Expect histogram bars across all 9 transformation panels and overlaid
    # normal density curves (default in gladder unless nonormal is given).
    rects <- regmatches(svg, gregexpr("<rect\\b", svg))[[1]]
    expect_true(length(rects) >= 9L, info = "gladder_mpg.svg expected histogram bar rectangles")
    paths <- regmatches(svg, gregexpr("<path\\b", svg))[[1]]
    expect_true(length(paths) >= 9L, info = "gladder_mpg.svg expected 9 overlaid normal density curves")
  }
})
