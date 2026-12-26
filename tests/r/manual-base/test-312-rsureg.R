# Stata 19 Base Reference Manual — sureg
# https://www.stata.com/manuals/rsureg.pdf
#
#   use "auto.dta", clear
#   sureg (price foreign length) (weight foreign length), small dfk
#   sureg (price weight = foreign length), small dfk
#   regress price foreign length
#   regress weight foreign length
#   sureg, notable noheader corr
#   test foreign

test_that("sureg: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price foreign length",
      "regress weight foreign length",
      "sureg (price foreign length) (weight foreign length), small dfk",
      "sureg (price weight = foreign length), small dfk",
      "sureg, notable noheader corr",
      "test foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "price\\s+74\\s+2\\s+2474\\.593\\s+0\\.3154\\s+16\\.35\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+74\\s+2\\s+250\\.2515\\s+0\\.8992\\s+316\\.54\\s+0\\.0000")
  expect_manual_output_match(res, "foreign\\s+2801\\.143\\s+766\\.117\\s+3\\.66\\s+0\\.000\\s+1286\\.674\\s+4315\\.611")
  expect_manual_output_match(res, "length\\s+90\\.21239\\s+15\\.83368\\s+5\\.70\\s+0\\.000\\s+58\\.91219\\s+121\\.5126")
  expect_manual_output_match(res, "weight\\s+0\\.5840\\s+1\\.0000")
  expect_manual_output_match(res, "Breusch-Pagan\\s+test\\s+of\\s+independence:\\s*chi2\\(1\\)\\s*=\\s*25\\.237,\\s*Pr\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*142\\)\\s*=\\s*17\\.99")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0000")
})
