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
  expect_manual_output_match(res, "Max\\s+obs\\s+in\\s+a\\s+bin\\s*=\\s*15")
  expect_manual_output_match(res, "Petal\\s+weight\\s*=\\s*2")
  expect_manual_output_match(res, "light\\s+1\\s+3\\s+1\\s+3\\s+3")
  expect_manual_output_match(res, "light\\s+1\\s+4\\s+5\\s+20\\s+20")
  expect_manual_output_match(res, "light\\s+1\\s+6\\s+1\\s+6\\s+6")
  expect_manual_output_match(res, "light\\s+1\\s+7\\s+1\\s+7\\s+7")
  expect_manual_output_match(res, "dark\\s+2\\s+5\\s+1\\s+10\\s+10")
  expect_manual_output_match(res, "dark\\s+2\\s+8\\s+1\\s+16\\s+15")
  expect_manual_plot_saved(res, "sunflower.svg")
})
