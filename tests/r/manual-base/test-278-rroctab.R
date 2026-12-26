# Stata 19 Base Reference Manual — roctab
# https://www.stata.com/manuals/rroctab.pdf
#
#   use "hanley.dta", clear
#   list disease rating in 1/9
#   roctab disease rating, table graph summary
#   roctab disease rating, detail
#   roctab disease rating, bamber
#   roctab disease rating, hanley binomial

test_that("roctab: manual example output", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "list disease rating in 1/9",
      "roctab disease rating, table graph summary",
      "roctab disease rating, detail",
      "roctab disease rating, bamber",
      "roctab disease rating, hanley binomial"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+33\\s+6\\s+6\\s+11\\s+2\\s+58")
  expect_manual_output_match(res, "1\\s+3\\s+2\\s+2\\s+11\\s+33\\s+51")
  expect_manual_output_match(res, "Total\\s+36\\s+8\\s+8\\s+22\\s+35\\s+109")
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307\\s+0\\.83295\\s+0\\.95339")
  expect_manual_output_match(res, "\\( >= 2 \\)\\s+94\\.12%\\s+56\\.90%\\s+74\\.31%\\s+2\\.1835\\s+0\\.1034")
  expect_manual_output_match(res, "\\( >= 5 \\)\\s+64\\.71%\\s+96\\.55%\\s+81\\.65%\\s+18\\.7647\\s+0\\.3655")
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0306\\s+0\\.83317\\s+0\\.95317")
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0320\\s+0\\.81559\\s+0\\.94180")
})
