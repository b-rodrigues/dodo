# Stata 19 Base Reference Manual — qc
# https://www.stata.com/manuals/rqc.pdf
#
#   use "ncu.dta"
#   describe
#   list in 1/5
#   cchart defects day, title(c chart for nonconforming transistors)

test_that("qc: manual example output", {
  res <- run_manual_example(
    c(
      'use "ncu.dta", clear',
      "describe",
      "list in 1/5",
      "cchart defects day, title(c chart for nonconforming transistors) saving(cchart.gph, replace)",
      "graph export cchart.svg, replace"
    )
    , data = c("ncu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+7")
  expect_manual_output_match(res, "5\\.\\s+5\\s+9")
  expect_manual_output_match(res, "20\\.36729")
  expect_manual_output_match(res, "10\\.6")
  expect_manual_output_match(res, "\\.8327076")
  expect_manual_output_match(res, "0 units are out of control\\.")
  expect_manual_plot_saved(res, "cchart.svg")
})

