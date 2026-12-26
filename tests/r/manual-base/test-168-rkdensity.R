# Stata 19 Base Reference Manual — kdensity
# https://www.stata.com/manuals/rkdensity.pdf
#
# Example 1 kernel density of coral trout lengths and stored bandwidth:
#   kdensity length
#   display r(bwidth)
#   kdensity length, bwidth(10)
# Examples 2-4 compare kernels and generate density variables:
#   kdensity weight, kernel(epanechnikov) nograph generate(x epan)
#   kdensity weight, kernel(parzen) nograph generate(x2 parzen)
#   kdensity weight, nograph generate(x fx)
#   kdensity weight if foreign==0, nograph generate(fx0) at(x)
#   kdensity weight if foreign==1, nograph generate(fx1) at(x)

test_that("kdensity: manual example 1 default and fixed bandwidths", {
  res <- run_manual_example(
    c(
      'use "trocolen.dta", clear',
      "kdensity length",
      'display "BW_DEFAULT=" r(bwidth)',
      'display "KERNEL_DEFAULT=" r(kernel)',
      "kdensity length, bwidth(10)",
      'display "BW10=" r(bwidth)',
      "kdensity length, bwidth(15)",
      'display "BW15=" r(bwidth)'
    ),
    data = "trocolen"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 20\\.1510")
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 10\\.0000")
  expect_manual_output_match(res, "kernel = epanechnikov, bandwidth = 15\\.0000")
  expect_equal(manual_num(res, "BW_DEFAULT"), 20.1510, tolerance = 5e-7)
  expect_equal(manual_num(res, "BW10"), 10, tolerance = 1e-12)
  expect_equal(manual_num(res, "BW15"), 15, tolerance = 1e-12)
})

test_that("kdensity: manual examples 2-4 generated densities and comparisons", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "kdensity weight, kernel(epanechnikov) nograph generate(x epan)",
      "kdensity weight, kernel(parzen) nograph generate(x2 parzen)",
      "confirm variable x epan x2 parzen",
      "kdensity weight, nograph generate(x fx)",
      'display "EW=" r(bwidth)',
      "kdensity weight if foreign==0, nograph generate(fx0) at(x)",
      "kdensity weight if foreign==1, nograph generate(fx1) at(x)",
      "confirm variable fx fx0 fx1 x",
      "count"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "EW"), 295.7504, tolerance = 5e-6)
})

test_that("kdensity: R oracle reproduces default bandwidth formula", {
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

  # Epanechnikov density at the mean should be positive and integrate to ~1
  # on a fine grid for the full sample of auto weights.
  epan <- function(z) ifelse(abs(z) < sqrt(5), 0.75 * (1 - z^2 / 5) / sqrt(5), 0)
  n <- nrow(auto)
  m <- min(sd(auto$weight), IQR(auto$weight, type = 2) / 1.349)
  h <- 0.9 * m / n^(1 / 5)
  grid <- seq(min(auto$weight) - 2 * h, max(auto$weight) + 2 * h, length.out = 4000)
  dens <- vapply(grid, function(x) mean(epan((x - auto$weight) / h)) / h, numeric(1))
  expect_equal(sum(dens) * diff(grid)[1], 1, tolerance = 1e-3)
})
