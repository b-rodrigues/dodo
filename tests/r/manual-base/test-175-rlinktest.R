# Stata 19 Base Reference Manual — linktest
# https://www.stata.com/manuals/rlinktest.pdf
#
# Example 1:
#   use "auto.dta"
#   regress mpg weight displ foreign
#   linktest
#   regress mpg weight c.weight#c.weight displ foreign
#   linktest

test_that("linktest: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ foreign",
      "linktest",
      "regress mpg weight c.weight#c.weight displ foreign",
      "linktest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # First linktest (misspecified linear model)
  expect_manual_output_match(res, "Model\\s+1670\\.71514\\s+2\\s+835\\.357572\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+772\\.744316\\s+71\\s+10\\.8837228\\s+R-squared\\s+=\\s+0\\.6837")
  expect_manual_output_match(res, "_hat\\s+-\\.4127198\\s+\\.6577736\\s+-0\\.63\\s+0\\.532\\s+-1\\.724283\\s+\\.8988434")
  expect_manual_output_match(res, "_hatsq\\s+\\.0338198\\s+\\.015624\\s+2\\.16\\s+0\\.034\\s+\\.0026664\\s+\\.0649732")
  expect_manual_output_match(res, "_cons\\s+14\\.00705\\s+6\\.713276\\s+2\\.09\\s+0\\.041\\s+\\.6211539\\s+27\\.39294")
  # Second linktest (model including weight squared)
  expect_manual_output_match(res, "Model\\s+1699\\.39489\\s+2\\s+849\\.697445\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+744\\.06457\\s+71\\s+10\\.4797827\\s+R-squared\\s+=\\s+0\\.6955")
  expect_manual_output_match(res, "_hat\\s+1\\.141987\\s+\\.7612218\\s+1\\.50\\s+0\\.138\\s+-\\.3758456\\s+2\\.659821")
  expect_manual_output_match(res, "_hatsq\\s+-\\.0031916\\s+\\.0170194\\s+-0\\.19\\s+0\\.852\\s+-\\.0371272\\s+\\.0307441")
  expect_manual_output_match(res, "_cons\\s+-1\\.50305\\s+8\\.196444\\s+-0\\.18\\s+0\\.855\\s+-17\\.84629\\s+14\\.84019")
})
