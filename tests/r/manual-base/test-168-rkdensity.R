# Stata 19 Base Reference Manual — kdensity
# https://www.stata.com/manuals/rkdensity.pdf
#
# Example 1: Histogram and kernel density estimate (trocolen.dta, 316 obs)
#   use "trocolen.dta", clear
#   histogram length, bins(18)
#   kdensity length
#   display r(bwidth)
#   kdensity length, bwidth(10)
#   kdensity length, bwidth(15)
#
# Example 2: Different kernels (auto.dta, 74 obs)
#   use "auto.dta", clear
#   kdensity weight, kernel(epanechnikov) nograph generate(x epan)
#   kdensity weight, kernel(parzen) nograph generate(x2 parzen)
#   label var epan "Epanechnikov density estimate"
#   label var parzen "Parzen density estimate"
#   line epan parzen x, sort ytitle("Density") legend(pos(6))
#
# Example 3: Density with overlaid normal density
#   kdensity weight, kernel(epanechnikov) normal
#
# Example 4: Compare two densities
#   use "auto.dta", clear
#   kdensity weight, nograph generate(x fx)
#   kdensity weight if foreign==0, nograph generate(fx0) at(x)
#   kdensity weight if foreign==1, nograph generate(fx1) at(x)
#   label var fx0 "Domestic cars"
#   label var fx1 "Foreign cars"
#   line fx0 fx1 x, sort ytitle(Density)
#
# Additional Quick Start / Syntax coverage:
#   All 8 kernels (epanechnikov, epan2, biweight, cosine, gaussian, parzen,
#   rectangle, triangle), n(#), student(#), twoway kdensity.

test_that("kdensity Ex 1: histogram, default and fixed bandwidths, and SVG outputs", {
  res <- run_manual_example(
    c(
      'use "trocolen.dta", clear',
      "histogram length, bins(18)",
      "graph export hist1.svg, replace",
      "kdensity length",
      'display "BW_DEFAULT=" r(bwidth)',
      'display "N_DEFAULT=" r(n)',
      'display "SCALE_DEFAULT=" r(scale)',
      'display "KERNEL_DEFAULT=" r(kernel)',
      "graph export kd1.svg, replace",
      "kdensity length, bwidth(10)",
      'display "BW10=" r(bwidth)',
      'display "N10=" r(n)',
      "graph export kd10.svg, replace",
      "kdensity length, bwidth(15)",
      'display "BW15=" r(bwidth)',
      'display "N15=" r(n)',
      "graph export kd15.svg, replace"
    ),
    data = "trocolen"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Histogram line from p. 4
  expect_manual_output_match(res, "\\(bin=18,\\s*start=226,\\s*width=19\\.777778\\)")
  expect_manual_plot_saved(res, "hist1.svg")
  hist_svg <- paste(readLines(file.path(res$workdir, "hist1.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg", hist_svg, fixed = TRUE))
  expect_gte(length(gregexpr("<rect\\b", hist_svg)[[1]]), 18L)

  # kdensity printed lines from pp. 5-6
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 20\\.1510")
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 10\\.0000")
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 15\\.0000")

  # Stored results r() from p. 9
  expect_equal(manual_num(res, "BW_DEFAULT"), 20.1510, tolerance = 5e-5)
  expect_equal(manual_num(res, "N_DEFAULT"), 50, tolerance = 0)
  expect_true(is.finite(manual_num(res, "SCALE_DEFAULT")) && manual_num(res, "SCALE_DEFAULT") > 0)
  expect_identical(manual_tag(res, "KERNEL_DEFAULT"), "epanechnikov")
  expect_equal(manual_num(res, "BW10"), 10, tolerance = 1e-12)
  expect_equal(manual_num(res, "N10"), 50, tolerance = 0)
  expect_equal(manual_num(res, "BW15"), 15, tolerance = 1e-12)
  expect_equal(manual_num(res, "N15"), 50, tolerance = 0)

  # Exported SVG structure
  for (f in c("kd1.svg", "kd10.svg", "kd15.svg")) {
    expect_manual_plot_saved(res, f)
    svg <- paste(readLines(file.path(res$workdir, f), warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg", svg, fixed = TRUE), info = paste(f, "missing <svg"))
    expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 1L, info = paste(f, "should contain 1 density curve path"))
    expect_true(grepl(">200<", svg, fixed = TRUE) && grepl(">600<", svg, fixed = TRUE), info = paste(f, "missing x-axis range 200..600"))
  }
})

test_that("kdensity Ex 1 SVG annotations match manual graph (title, y-axis label, note)", {
  res <- run_manual_example(
    c(
      'use "trocolen.dta", clear',
      "kdensity length",
      "graph export kd1.svg, replace"
    ),
    data = "trocolen"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "kd1.svg")
  svg <- paste(readLines(file.path(res$workdir, "kd1.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("Kernel density estimate", svg, fixed = TRUE), info = "kd1.svg missing title 'Kernel density estimate'")
  expect_true(grepl(">Density<", svg, fixed = TRUE), info = "kd1.svg missing y-axis title 'Density'")
  expect_true(grepl("kernel = epanechnikov, bandwidth = 20.1510", svg, fixed = TRUE), info = "kd1.svg missing kernel/bandwidth note")
})

test_that("kdensity Ex 2: Epanechnikov vs Parzen kernels, generated grid, and line plot", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, kernel(epanechnikov) nograph generate(x epan)",
      'display "EPAN_BW=" r(bwidth)',
      'display "EPAN_N=" r(n)',
      'display "EPAN_K=" r(kernel)',
      "kdensity weight, kernel(parzen) nograph generate(x2 parzen)",
      'display "PARZ_BW=" r(bwidth)',
      'display "PARZ_N=" r(n)',
      'display "PARZ_K=" r(kernel)',
      "confirm variable x epan x2 parzen",
      'display "X1=" x[1]',
      'display "X50=" x[50]',
      'display "X51=" x[51]',
      'display "EP1=" epan[1]',
      'display "EP50=" epan[50]',
      'display "PA1=" parzen[1]',
      'display "PA50=" parzen[50]',
      'label var epan "Epanechnikov density estimate"',
      'label var parzen "Parzen density estimate"',
      'line epan parzen x, sort ytitle("Density") legend(pos(6))',
      "graph export ex2.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 295\\.7504")
  expect_manual_output_match(res, "kernel = parzen, bandwidth = 295\\.7504")

  expect_equal(manual_num(res, "EPAN_BW"), 295.7504, tolerance = 5e-5)
  expect_equal(manual_num(res, "EPAN_N"), 50, tolerance = 0)
  expect_identical(manual_tag(res, "EPAN_K"), "epanechnikov")
  expect_equal(manual_num(res, "PARZ_BW"), 295.7504, tolerance = 5e-5)
  expect_equal(manual_num(res, "PARZ_N"), 50, tolerance = 0)
  expect_identical(manual_tag(res, "PARZ_K"), "parzen")

  # Generated evaluation points and exact densities
  expect_equal(manual_num(res, "X1"), 1760, tolerance = 1e-9)
  expect_equal(manual_num(res, "X50"), 4840, tolerance = 1e-9)
  expect_identical(manual_tag(res, "X51"), ".")
  expect_equal(manual_num(res, "EP1"), 0.0002349447, tolerance = 1e-8)
  expect_equal(manual_num(res, "EP50"), 0.0000410830, tolerance = 1e-8)
  expect_equal(manual_num(res, "PA1"), 0.0002294839, tolerance = 1e-8)
  expect_equal(manual_num(res, "PA50"), 0.0000860846, tolerance = 1e-8)

  # Exported comparison line plot SVG
  expect_manual_plot_saved(res, "ex2.svg")
  svg <- paste(readLines(file.path(res$workdir, "ex2.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg", svg, fixed = TRUE))
  expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "ex2.svg should contain 2 curves")
  expect_true(grepl(">Density<", svg, fixed = TRUE))
  expect_true(grepl("Epanechnikov density estimate", svg, fixed = TRUE))
  expect_true(grepl("Parzen density estimate", svg, fixed = TRUE))
})

test_that("kdensity Ex 3: overlaid normal density option", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, kernel(epanechnikov) normal",
      'display "NORM_BW=" r(bwidth)',
      'display "NORM_K=" r(kernel)',
      "graph export ex3.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 295\\.7504")
  expect_equal(manual_num(res, "NORM_BW"), 295.7504, tolerance = 5e-5)
  expect_identical(manual_tag(res, "NORM_K"), "epanechnikov")

  expect_manual_plot_saved(res, "ex3.svg")
  svg <- paste(readLines(file.path(res$workdir, "ex3.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg", svg, fixed = TRUE))
  expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "ex3.svg should overlay Normal density curve (2 paths)")
  expect_true(grepl("Normal density", svg, fixed = TRUE), info = "ex3.svg missing 'Normal density' legend label")
})

test_that("kdensity Ex 4: compare domestic and foreign densities using at()", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, nograph generate(x fx)",
      'display "FX_BW=" r(bwidth)',
      'display "FX_N=" r(n)',
      "kdensity weight if foreign==0, nograph generate(fx0) at(x)",
      'display "FX0_BW=" r(bwidth)',
      'display "FX0_N=" r(n)',
      "kdensity weight if foreign==1, nograph generate(fx1) at(x)",
      'display "FX1_BW=" r(bwidth)',
      'display "FX1_N=" r(n)',
      'display "FX0_1=" fx0[1]',
      'display "FX0_50=" fx0[50]',
      'display "FX0_51=" fx0[51]',
      'display "FX1_1=" fx1[1]',
      'display "FX1_50=" fx1[50]',
      "confirm variable x fx fx0 fx1",
      'label var fx0 "Domestic cars"',
      'label var fx1 "Foreign cars"',
      "line fx0 fx1 x, sort ytitle(Density)",
      "graph export ex4.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "FX_BW"), 295.7504, tolerance = 5e-5)
  expect_equal(manual_num(res, "FX_N"), 50, tolerance = 0)
  expect_equal(manual_num(res, "FX0_BW"), 283.9579, tolerance = 5e-5)
  expect_equal(manual_num(res, "FX1_BW"), 210.0145, tolerance = 5e-5)
  expect_equal(manual_num(res, "FX0_1"), 0.0000985533, tolerance = 1e-8)
  expect_equal(manual_num(res, "FX0_50"), 0.0000583513, tolerance = 1e-8)
  expect_identical(manual_tag(res, "FX0_51"), ".")
  expect_equal(manual_num(res, "FX1_1"), 0.0005578200, tolerance = 1e-8)
  expect_equal(manual_num(res, "FX1_50"), 0, tolerance = 1e-12)

  # Exported comparison plot SVG
  expect_manual_plot_saved(res, "ex4.svg")
  svg <- paste(readLines(file.path(res$workdir, "ex4.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg", svg, fixed = TRUE))
  expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "ex4.svg should contain 2 curves")
  expect_true(grepl(">Density<", svg, fixed = TRUE))
  expect_true(grepl("Domestic cars", svg, fixed = TRUE))
  expect_true(grepl("Foreign cars", svg, fixed = TRUE))

  # r(n) must be the count of evaluation points (50 nonmissing values in x), not total dataset obs (74).
  expect_equal(manual_num(res, "FX0_N"), 50, tolerance = 0)
  expect_equal(manual_num(res, "FX1_N"), 50, tolerance = 0)
})

test_that("kdensity: all 8 kernel names and n(#) option", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, nograph generate(xg dg) n(20)",
      'display "N20=" r(n)',
      "count if !missing(xg)",
      "kdensity weight, kernel(epanechnikov) nograph",
      'display "K1=" r(kernel)',
      "kdensity weight, kernel(epan2) nograph",
      'display "K2=" r(kernel)',
      "kdensity weight, kernel(biweight) nograph",
      'display "K3=" r(kernel)',
      "kdensity weight, kernel(cosine) nograph",
      'display "K4=" r(kernel)',
      "kdensity weight, kernel(gaussian) nograph",
      'display "K5=" r(kernel)',
      "kdensity weight, kernel(parzen) nograph",
      'display "K6=" r(kernel)',
      "kdensity weight, kernel(rectangle) nograph",
      'display "K7=" r(kernel)',
      "kdensity weight, kernel(triangle) nograph",
      'display "K8=" r(kernel)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "N20"), 20, tolerance = 0)
  expect_manual_output_match(res, "^\\s*20\\s*$")
  expect_identical(manual_tag(res, "K1"), "epanechnikov")
  expect_identical(manual_tag(res, "K2"), "epan2")
  expect_identical(manual_tag(res, "K3"), "biweight")
  expect_identical(manual_tag(res, "K4"), "cosine")
  expect_identical(manual_tag(res, "K5"), "gaussian")
  expect_identical(manual_tag(res, "K6"), "parzen")
  expect_identical(manual_tag(res, "K7"), "rectangle")
  expect_identical(manual_tag(res, "K8"), "triangle")
})

test_that("kdensity: student(#) overlaid density curve", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, student(5)",
      "graph export st.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "st.svg")
  svg <- paste(readLines(file.path(res$workdir, "st.svg"), warn = FALSE), collapse = "\n")
  expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "st.svg should overlay Student's t density curve (2 paths)")
})

test_that("kdensity Quick Start: twoway kdensity overlay", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "twoway kdensity weight if foreign==0 || kdensity weight if foreign==1",
      "graph export twkd.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "twkd.svg")
  twkd_path <- file.path(res$workdir, "twkd.svg")
  if (file.exists(twkd_path)) {
    svg <- paste(readLines(twkd_path, warn = FALSE), collapse = "\n")
    expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "twkd.svg should contain 2 kdensity curves")
  }
})

test_that("kdensity: R oracle reproduces default bandwidth and kernel formulas", {
  trocolen <- as.data.frame(haven::read_dta(manual_data_path("trocolen")))
  auto <- as.data.frame(manual_auto_df())

  bw <- function(x) {
    n <- length(x)
    # Stata-type quartiles (type 2) reproduce the manual's IQR.
    iqr <- IQR(x, type = 2)
    m <- min(sd(x), iqr / 1.349)
    0.9 * m / n^(1 / 5)
  }
  expect_equal(nrow(trocolen), 316)
  expect_equal(round(bw(trocolen$length), 4), 20.1510)
  expect_equal(round(bw(auto$weight), 4), 295.7504)
  expect_equal(round(bw(auto$weight[auto$foreign == 0]), 4), 283.9579)
  expect_equal(round(bw(auto$weight[auto$foreign == 1]), 4), 210.0145)

  # All 8 kernel formulas from manual p. 9 integrate to 1.
  kernels <- list(
    epanechnikov = function(z) ifelse(abs(z) < sqrt(5), 0.75 * (1 - z^2 / 5) / sqrt(5), 0),
    epan2 = function(z) ifelse(abs(z) < 1, 0.75 * (1 - z^2), 0),
    biweight = function(z) ifelse(abs(z) < 1, (15 / 16) * (1 - z^2)^2, 0),
    cosine = function(z) ifelse(abs(z) < 0.5, 1 + cos(2 * pi * z), 0),
    gaussian = function(z) dnorm(z),
    parzen = function(z) {
      az <- abs(z)
      ifelse(az <= 0.5, 4 / 3 - 8 * az^2 + 8 * az^3, ifelse(az <= 1, 8 * (1 - az)^3 / 3, 0))
    },
    rectangle = function(z) ifelse(abs(z) < 1, 0.5, 0),
    triangle = function(z) ifelse(abs(z) < 1, 1 - abs(z), 0)
  )
  for (nm in names(kernels)) {
    val <- integrate(kernels[[nm]], -8, 8)$value
    expect_equal(val, 1, tolerance = 1e-6, info = paste("Kernel", nm, "integral != 1"))
  }

  # Epanechnikov density on trocolen and auto endpoints match manual formula.
  h_tro <- bw(trocolen$length)
  expect_equal(mean(kernels$epanechnikov((226 - trocolen$length) / h_tro)) / h_tro, 0.0007574601, tolerance = 1e-8)
  expect_equal(mean(kernels$epanechnikov((582 - trocolen$length) / h_tro)) / h_tro, 0.0000922959, tolerance = 1e-8)
})
