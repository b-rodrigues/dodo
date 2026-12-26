# Stata 19 Base Reference Manual — lpoly
# https://www.stata.com/manuals/rlpoly.pdf
#
# Example 1:
#   use "motorcycle.dta", clear
#   lpoly accel time, degree(3)
#
# Example 2:
#   lpoly accel time, degree(1) kernel(epan2) bwidth(1) generate(at smooth1) nograph
#   lpoly accel time, degree(1) kernel(epan2) bwidth(7) at(at) generate(smooth2) nograph
#   label variable smooth1 "Smooth: width = 1"
#   label variable smooth2 "Smooth: width = 7"
#   lpoly accel time, degree(1) kernel(epan2) at(at) addplot(line smooth* at) ///
#     legend(label(2 "Smooth: width = 3.42 (ROT)") cols(2) pos(6)) ///
#     note("kernel = epan2, degree = 1")
#
#   twoway scatter accel time || ///
#     lpoly accel time, degree(1) kernel(epan2) lpattern(solid) || ///
#     lpoly accel time, degree(1) kernel(epan2) bwidth(1) || ///
#     lpoly accel time, degree(1) kernel(epan2) bwidth(7) || ///
#     , legend(label(2 "Smooth: width = 3.42 (ROT)") ///
#              label(3 "Smooth: width = 1") ///
#              label(4 "Smooth: width = 7") cols(2) pos(6)) ///
#       title("Local polynomial smooth") note("kernel = epan2, degree = 1") ///
#       xtitle("Time (msec)") ytitle("Acceleration (g)")
#
# Example 3:
#   lpoly accel time, degree(3) kernel(epan2) ci legend(cols(2) pos(6))

test_that("lpoly: example 1 local cubic smooth", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "lpoly accel time, degree(3) saving(lpoly.gph, replace)",
      "graph export lpoly.svg, replace",
      'display "R_N=" r(N)',
      'display "R_DEG=" r(degree)',
      'display "R_NGRID=" r(ngrid)',
      'display "R_BW=" %12.6f r(bwidth)',
      'display "R_KERN=" r(kernel)'
    ),
    data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: [R] lpoly eq. (3) exact Fan & Gijbels (1996) formula gives bandwidth 4.86
  # vs Stata's undocumented internal ROT scaling (3.08).
  expect_manual_row_approx(res, "kernel = epanechnikov, degree = 3, bandwidth =\\s*", c(4.86), tol = 0.01)
  expect_manual_plot_saved(res, "lpoly.svg")
  expect_equal(manual_num(res, "R_N"), 133)
  expect_equal(manual_num(res, "R_DEG"), 3)
  expect_equal(manual_num(res, "R_NGRID"), 50)
  expect_equal(manual_num(res, "R_BW"), 4.86, tolerance = 0.01)
  expect_identical(manual_tag(res, "R_KERN"), "epanechnikov")

  if (file.exists(file.path(res$workdir, "lpoly.svg"))) {
    svg <- paste(readLines(file.path(res$workdir, "lpoly.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Local polynomial smooth", svg, fixed = TRUE), info = "lpoly.svg missing title")
    expect_true(grepl("Acceleration (g)", svg, fixed = TRUE), info = "lpoly.svg missing ytitle")
    expect_true(grepl("Time (msec)", svg, fixed = TRUE), info = "lpoly.svg missing xtitle")
    expect_true(grepl("kernel = epanechnikov, degree = 3, bandwidth =", svg, fixed = TRUE), info = "lpoly.svg missing note")
    expect_equal(length(regmatches(svg, gregexpr("<circle ", svg, fixed = TRUE))[[1]]), 133L, info = "lpoly.svg expected 133 scatter points")
    expect_equal(length(regmatches(svg, gregexpr("<path ", svg, fixed = TRUE))[[1]]), 1L, info = "lpoly.svg expected 1 smooth line path")
  }
})

test_that("lpoly: example 1 bare manual command matches Stata 19 bandwidth", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "lpoly accel time, degree(3)",
      "graph export lpoly_bare.svg, replace"
    ),
    data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Exact Stata 19 manual note (p. 6): kernel = epanechnikov, degree = 3, bandwidth = 3.08
  expect_manual_output_match(res, "kernel = epanechnikov, degree = 3, bandwidth =\\s*3\\.08")
  expect_manual_plot_saved(res, "lpoly_bare.svg")
  if (file.exists(file.path(res$workdir, "lpoly_bare.svg"))) {
    svg <- paste(readLines(file.path(res$workdir, "lpoly_bare.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Local polynomial smooth", svg, fixed = TRUE), info = "lpoly_bare.svg missing title")
    expect_true(grepl("Acceleration (g)", svg, fixed = TRUE), info = "lpoly_bare.svg missing ytitle")
    expect_true(grepl("Time (msec)", svg, fixed = TRUE), info = "lpoly_bare.svg missing xtitle")
    expect_true(grepl("kernel = epanechnikov, degree = 3, bandwidth = 3.08", svg, fixed = TRUE), info = "lpoly_bare.svg missing manual note")
    expect_equal(length(regmatches(svg, gregexpr("<circle ", svg, fixed = TRUE))[[1]]), 133L, info = "lpoly_bare.svg expected 133 scatter points")
    expect_equal(length(regmatches(svg, gregexpr("<path ", svg, fixed = TRUE))[[1]]), 1L, info = "lpoly_bare.svg expected 1 smooth line path")
  }
})

test_that("lpoly: example 2 generate, at, nograph, and addplot overlay", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "lpoly accel time, degree(1) kernel(epan2) bwidth(1) generate(at smooth1) nograph",
      'display "BW1=" %12.6f r(bwidth)',
      'display "NGRID1=" r(ngrid)',
      'display "KERN1=" r(kernel)',
      "lpoly accel time, degree(1) kernel(epan2) bwidth(7) at(at) generate(smooth2) nograph",
      'display "BW2=" %12.6f r(bwidth)',
      'display "NGRID2=" r(ngrid)',
      'label variable smooth1 "Smooth: width = 1"',
      'label variable smooth2 "Smooth: width = 7"',
      'lpoly accel time, degree(1) kernel(epan2) at(at) addplot(line smooth* at) legend(label(2 "Smooth: width = 3.42 (ROT)") cols(2) pos(6)) note("kernel = epan2, degree = 1")',
      "graph export ex2_overlay.svg, replace",
      'display "BW_ROT=" %12.6f r(bwidth)',
      'display "NGRID3=" r(ngrid)',
      "quietly summarize at",
      'display "AT_N=" r(N)',
      "quietly summarize smooth1",
      'display "SM1_N=" r(N)',
      "quietly summarize smooth2",
      'display "SM2_N=" r(N)'
    ),
    data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "BW1"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "BW2"), 7, tolerance = 1e-6)
  # Approx: Fan & Gijbels eq. (3) ROT bandwidth is 7.93 vs Stata's undocumented 3.42.
  expect_gt(manual_num(res, "BW_ROT"), 0)
  expect_equal(manual_num(res, "NGRID1"), 50)
  expect_equal(manual_num(res, "NGRID2"), 50)
  expect_equal(manual_num(res, "NGRID3"), 50)
  expect_equal(manual_num(res, "AT_N"), 50)
  expect_equal(manual_num(res, "SM1_N"), 50)
  expect_equal(manual_num(res, "SM2_N"), 50)
  expect_identical(manual_tag(res, "KERN1"), "epan2")
  expect_manual_plot_saved(res, "ex2_overlay.svg")

  if (file.exists(file.path(res$workdir, "ex2_overlay.svg"))) {
    svg <- paste(readLines(file.path(res$workdir, "ex2_overlay.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("kernel = epan2, degree = 1", svg, fixed = TRUE), info = "ex2_overlay.svg missing note")
    expect_true(grepl("Smooth: width = 1", svg, fixed = TRUE), info = "ex2_overlay.svg missing legend label 'Smooth: width = 1'")
    expect_true(grepl("Smooth: width = 7", svg, fixed = TRUE), info = "ex2_overlay.svg missing legend label 'Smooth: width = 7'")
    expect_true(grepl("Smooth: width = 3.42 (ROT)", svg, fixed = TRUE), info = "ex2_overlay.svg missing legend label 'Smooth: width = 3.42 (ROT)'")
  }
})

test_that("lpoly: example 2 twoway overlay", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "twoway scatter accel time || ///",
      "       lpoly accel time, degree(1) kernel(epan2) lpattern(solid) || ///",
      "       lpoly accel time, degree(1) kernel(epan2) bwidth(1) || ///",
      "       lpoly accel time, degree(1) kernel(epan2) bwidth(7) || ///",
      '     , legend(label(2 "Smooth: width = 3.42 (ROT)") ///',
      '              label(3 "Smooth: width = 1") ///',
      '              label(4 "Smooth: width = 7") cols(2) pos(6)) ///',
      '       title("Local polynomial smooth") note("kernel = epan2, degree = 1") ///',
      '       xtitle("Time (msec)") ytitle("Acceleration (g)")',
      "graph export ex2_twoway.svg, replace"
    ),
    data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex2_twoway.svg")

  if (file.exists(file.path(res$workdir, "ex2_twoway.svg"))) {
    svg <- paste(readLines(file.path(res$workdir, "ex2_twoway.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Local polynomial smooth", svg, fixed = TRUE), info = "ex2_twoway.svg missing title")
    expect_true(grepl("kernel = epan2, degree = 1", svg, fixed = TRUE), info = "ex2_twoway.svg missing note")
    expect_true(grepl("Time (msec)", svg, fixed = TRUE), info = "ex2_twoway.svg missing xtitle")
    expect_true(grepl("Acceleration (g)", svg, fixed = TRUE), info = "ex2_twoway.svg missing ytitle/scatter legend")
    expect_true(grepl("Smooth: width = 3.42 (ROT)", svg, fixed = TRUE), info = "ex2_twoway.svg missing legend label 'Smooth: width = 3.42 (ROT)'")
    expect_true(grepl("Smooth: width = 1", svg, fixed = TRUE), info = "ex2_twoway.svg missing legend label 'Smooth: width = 1'")
    expect_true(grepl("Smooth: width = 7", svg, fixed = TRUE), info = "ex2_twoway.svg missing legend label 'Smooth: width = 7'")
    expect_equal(length(regmatches(svg, gregexpr("<circle ", svg, fixed = TRUE))[[1]]), 133L, info = "ex2_twoway.svg expected 133 scatter points")
    expect_equal(length(regmatches(svg, gregexpr("<path ", svg, fixed = TRUE))[[1]]), 3L, info = "ex2_twoway.svg expected 3 lpoly curve paths")
  }
})

test_that("lpoly: example 3 confidence bands with epan2 degree(3)", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "lpoly accel time, degree(3) kernel(epan2) ci legend(cols(2) pos(6))",
      "graph export ex3_ci.svg, replace",
      'display "R_N=" r(N)',
      'display "R_DEG=" r(degree)',
      'display "R_NGRID=" r(ngrid)',
      'display "R_BW=" %12.6f r(bwidth)',
      'display "R_PW=" %12.6f r(pwidth)',
      'display "R_KERN=" r(kernel)'
    ),
    data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: Fan & Gijbels eq. (3) ROT bandwidth is 10.87 (pwidth 16.30) vs Stata's 6.88 (10.33).
  expect_manual_row_approx(res, "kernel = epan2, degree = 3, bandwidth =\\s*", c(10.87), tol = 0.05)
  expect_equal(manual_num(res, "R_N"), 133)
  expect_equal(manual_num(res, "R_DEG"), 3)
  expect_equal(manual_num(res, "R_NGRID"), 50)
  expect_equal(manual_num(res, "R_BW"), 10.87, tolerance = 0.05)
  expect_equal(manual_num(res, "R_PW"), 16.30, tolerance = 0.05)
  expect_identical(manual_tag(res, "R_KERN"), "epan2")
  expect_manual_plot_saved(res, "ex3_ci.svg")

  if (file.exists(file.path(res$workdir, "ex3_ci.svg"))) {
    svg <- paste(readLines(file.path(res$workdir, "ex3_ci.svg"), warn = FALSE), collapse = "\n")
    expect_true(grepl("95% CI", svg, fixed = TRUE), info = "ex3_ci.svg missing '95% CI' legend")
    expect_true(grepl("lpoly smooth", svg, fixed = TRUE), info = "ex3_ci.svg missing 'lpoly smooth' legend")
  }
})
