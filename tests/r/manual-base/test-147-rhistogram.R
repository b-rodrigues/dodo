# Stata 19 Base Reference Manual — histogram
# https://www.stata.com/manuals/rhistogram.pdf
#
# Examples cover continuous histograms of sp500 volume (density, fraction,
# frequency, and normal overlay), discrete histograms of auto mpg with
# addlabels/xlabel and by(foreign) variants, and a weighted discrete histogram
# of voter candidate choice by income:
#   histogram volume
#   histogram volume, fraction
#   histogram volume, frequency
#   summarize volume
#   histogram volume, freq normal
#   histogram mpg
#   histogram mpg, discrete
#   histogram mpg, discrete freq addlabels xlabel(12(2)42)
#   histogram mpg, discrete by(foreign)
#   histogram mpg, discrete by(foreign, col(1))
#   histogram mpg, discrete by(foreign, total)
#   histogram candi [fweight=pop], discrete fraction by(inc, total)
#       gap(40) xlabel(2 3 4, valuelabel)

test_that("histogram: manual continuous, discrete, by, and weighted examples", {
  res <- run_manual_example(
    c(
      'use "sp500.dta", clear',
      "histogram volume",
      "histogram volume, fraction",
      "histogram volume, frequency",
      "summarize volume",
      "histogram volume, normal",
      "histogram volume, freq normal",
      'use "auto.dta", clear',
      "histogram mpg",
      "histogram mpg, discrete",
      "histogram mpg, discrete freq addlabels xlabel(12(2)42)",
      "histogram mpg, discrete by(foreign)",
      "histogram mpg, discrete by(foreign, col(1))",
      "histogram mpg, discrete by(foreign, total)",
      'use "voter.dta", clear',
      "histogram candi [fweight=pop], discrete fraction by(inc, total) gap(40) xlabel(2 3 4, valuelabel)"
    ),
    data = c("sp500", "voter")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(bin=15, start=4103, width=1280\\.3533\\)")
  expect_manual_output_match(res, "volume\\s+248\\s+12320\\.68\\s+2585\\.929\\s+4103\\s+23308\\.3")
  expect_manual_output_match(res, "\\(bin=8, start=12, width=3\\.625\\)")
  expect_manual_output_match(res, "\\(start=12, width=1\\)")
})

test_that("histogram: R oracle confirms default bin rules and input distributions", {
  sp <- as.data.frame(haven::read_dta(manual_data_path("sp500")))
  expect_equal(dim(sp), c(248, 7))
  expect_equal(min(sp$volume), 4103)
  expect_equal(nbins <- floor(sqrt(nrow(sp))), 15)
  expect_equal((max(sp$volume) - min(sp$volume)) / nbins, 1280.3533, tolerance = 5e-4)

  auto <- as.data.frame(manual_auto_df())
  expect_equal(nrow(auto), 74)
  expect_equal(length(unique(auto$mpg)), 21)
  expect_equal(nbins_auto <- floor(sqrt(nrow(auto))), 8)
  expect_equal((max(auto$mpg) - min(auto$mpg)) / nbins_auto, 3.625)

  voter <- as.data.frame(haven::read_dta(manual_data_path("voter")))
  expect_equal(dim(voter), c(15, 5))
  expect_setequal(unique(voter$candi), c(2, 3, 4))
  expect_setequal(unique(voter$inc), 1:5)
  expect_true(all(voter$pop > 0))
})
