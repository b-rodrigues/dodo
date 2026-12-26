# Stata 19 Base Reference Manual — spikeplot
# https://www.stata.com/manuals/rspikeplot.pdf
#
#   use "ghanaage.dta"
#   spikeplot age [fw=pop], ytitle("Population in 1,000s") xlab(0(10)90) xmtick(5(10)85)

test_that("spikeplot: manual example output", {
  res <- run_manual_example(
    c(
      'use "ghanaage.dta", clear',
      "spikeplot age [fw=pop], ytitle(\"Population in 1,000s\") xlab(0(10)90) xmtick(5(10)85)",
      "graph export spikeplot.svg, replace"
    )
    , data = c("ghanaage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "spikeplot.svg")
})

