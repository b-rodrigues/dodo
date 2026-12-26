# Stata 19 Base Reference Manual — lowess
# https://www.stata.com/manuals/rlowess.pdf
#
#   use "lowess1.dta"
#   lowess h1 depth
#   lowess h1 depth, bwidth(.4)

test_that("lowess: manual example output", {
  res <- run_manual_example(
    c(
      'use "lowess1.dta", clear',
      "lowess h1 depth, saving(default.gph, replace)",
      "lowess h1 depth, bwidth(.4) saving(bw40.gph, replace)",
      "graph export default.svg, replace"
    )
    , data = c("lowess1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "bandwidth = \\.8")
  expect_manual_output_match(res, "bandwidth = \\.4")
  expect_manual_plot_saved(res, "default.svg")
})

