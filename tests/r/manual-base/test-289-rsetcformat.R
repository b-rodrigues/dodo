# Stata 19 Base Reference Manual — setcformat
# https://www.stata.com/manuals/rsetcformat.pdf
#
#   use "auto.dta", clear
#   regress mpg weight displacement
#   set cformat %9.2f
#   regress mpg weight displacement
#   regress mpg weight displacement, cformat(%9.3f)
#   set cformat
#   regress mpg weight displacement

test_that("setcformat: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displacement",
      "set cformat %9.2f",
      "regress mpg weight displacement",
      "regress mpg weight displacement, cformat(%9.3f)",
      "set cformat",
      "regress mpg weight displacement"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1595\\.40969\\s+2\\s+797\\.704846\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+848\\.049768\\s+71\\s+11\\.9443629\\s+R-squared\\s+=\\s+0\\.6529")
  expect_manual_output_match(res, "weight\\s+-0\\.01\\s+0\\.00\\s+-5\\.63\\s+0\\.000\\s+-0\\.01\\s+-0\\.00")
  expect_manual_output_match(res, "_cons\\s+40\\.08\\s+2\\.02\\s+19\\.84\\s+0\\.000\\s+36\\.06\\s+44\\.11")
  expect_manual_output_match(res, "weight\\s+-0\\.007\\s+0\\.001\\s+-5\\.63\\s+0\\.000\\s+-0\\.009\\s+-0\\.004")
  expect_manual_output_match(res, "_cons\\s+40\\.085\\s+2\\.020\\s+19\\.84\\s+0\\.000\\s+36\\.057\\s+44\\.113")
  expect_equal(
    sum(grepl("weight\\s+-\\.0065671\\s+\\.0011662\\s+-5\\.63\\s+0\\.000\\s+-\\.0088925\\s+-\\.0042417", res$lines)),
    2L,
    info = res$output
  )
})
