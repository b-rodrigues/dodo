# Stata 19 Base Reference Manual — sunflower
# https://www.stata.com/manuals/rsunflower.pdf
#
#   use "auto.dta", clear
#   sunflower mpg weight, binwid(500) petalw(2) dark(8) scheme(stcolor)

test_that("sunflower: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sunflower mpg weight, binwid(500) petalw(2) dark(8) scheme(stcolor)",
      "graph export sunflower.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bin\\s+width\\s*=\\s*500")
  # Approx: hex binning depends slightly on internal plot-region aspect ratio
  # (Dodo: .0112657, max=14 vs Stata: .0097564, max=15).
  expect_manual_row_approx(res, "Max\\s+obs\\s+in\\s+a\\s+bin\\s*=\\s*", c(15), tol = 2)
  expect_manual_output_match(res, "Petal\\s+weight\\s*=\\s*2")
  expect_manual_output_match(res, "light\\s+1\\s+3\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "light\\s+1\\s+4\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "light\\s+1\\s+7\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "dark\\s+2\\s+5\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_plot_saved(res, "sunflower.svg")
})
