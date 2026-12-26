# Stata 19 Base Reference Manual — linktest
# https://www.stata.com/manuals/rlinktest.pdf
#
# Example 1:
#   use "auto.dta"
#   regress mpg weight displ foreign
#   linktest
#   regress mpg weight c.weight#c.weight displ foreign
#   linktest
#
# Example 2:
#   use "auto.dta"
#   gen gpm = 1/mpg
#   regress gpm weight displ foreign
#   linktest
#
# Example 3:
#   use "auto.dta"
#   logit foreign mpg weight, nolog
#   linktest, nolog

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

test_that("linktest: Example 2 (gpm regression)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gen gpm = 1/mpg",
      "regress gpm weight displ foreign",
      "linktest"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # regress gpm weight displ foreign
  expect_manual_output_match(res, "F\\(3,\\s*70\\)\\s*=\\s*76\\.33")
  expect_manual_output_match(res, "Model\\s+\\.009157962\\s+3\\s+\\.003052654\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+\\.002799666\\s+70\\s+\\.000039995\\s+R-squared\\s+=\\s+0\\.7659")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.7558")
  expect_manual_output_match(res, "Total\\s+\\.011957628\\s+73\\s+\\.000163803\\s+Root\\s+MSE\\s+=\\s+\\.00632")
  expect_manual_output_match(res, "weight\\s+\\.0000144\\s+2\\.15e-06\\s+6\\.72\\s+0\\.000\\s+\\.0000102\\s+\\.0000187")
  expect_manual_output_match(res, "displacement\\s+\\.0000186\\s+\\.0000186\\s+1\\.00\\s+0\\.319\\s+-\\.0000184\\s+\\.0000557")
  expect_manual_output_match(res, "foreign\\s+\\.0066981\\s+\\.0020531\\s+3\\.26\\s+0\\.002\\s+\\.0026034\\s+\\.0107928")
  expect_manual_output_match(res, "_cons\\s+\\.0008917\\s+\\.0043337\\s+0\\.21\\s+0\\.838\\s+-\\.0077515\\s+\\.009535")
  # linktest after gpm regression
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*117\\.06")
  expect_manual_output_match(res, "Model\\s+\\.009175219\\s+2\\s+\\.004587609\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+\\.002782409\\s+71\\s+\\.000039189\\s+R-squared\\s+=\\s+0\\.7673")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s+=\\s+0\\.7608")
  expect_manual_output_match(res, "Total\\s+\\.011957628\\s+73\\s+\\.000163803\\s+Root\\s+MSE\\s+=\\s+\\.00626")
  expect_manual_output_match(res, "_hat\\s+\\.6608413\\s+\\.515275\\s+1\\.28\\s+0\\.204\\s+-\\.3665877\\s+1\\.68827")
  expect_manual_output_match(res, "_hatsq\\s+3\\.275857\\s+4\\.936655\\s+0\\.66\\s+0\\.509\\s+-6\\.567553\\s+13\\.11927")
  expect_manual_output_match(res, "_cons\\s+\\.008365\\s+\\.0130468\\s+0\\.64\\s+0\\.523\\s+-\\.0176496\\s+\\.0343795")
})

test_that("linktest: Example 3 (logit)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "logit foreign mpg weight, nolog",
      "linktest, nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # logit foreign mpg weight, nolog
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s*=\\s*35\\.72")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-27\\.175156\\s+Pseudo\\s+R2\\s+=\\s+0\\.3966")
  expect_manual_output_match(res, "mpg\\s+-\\.1685869\\s+\\.0919175\\s+-1\\.83\\s+0\\.067\\s+-\\.3487418\\s+\\.011568")
  expect_manual_output_match(res, "weight\\s+-\\.0039067\\s+\\.0010116\\s+-3\\.86\\s+0\\.000\\s+-\\.0058894\\s+-\\.001924")
  expect_manual_output_match(res, "_cons\\s+13\\.70837\\s+4\\.518709\\s+3\\.03\\s+0\\.002\\s+4\\.851859\\s+22\\.56487")
  # linktest, nolog
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s*=\\s*36\\.83")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-26\\.615714\\s+Pseudo\\s+R2\\s+=\\s+0\\.4090")
  expect_manual_output_match(res, "_hat\\s+\\.8438531\\s+\\.2738759\\s+3\\.08\\s+0\\.002\\s+\\.3070661\\s+1\\.38064")
  expect_manual_output_match(res, "_hatsq\\s+-\\.1559115\\s+\\.1568642\\s+-0\\.99\\s+0\\.320\\s+-\\.4633596\\s+\\.1515366")
  expect_manual_output_match(res, "_cons\\s+\\.2630557\\s+\\.4299598\\s+0\\.61\\s+0\\.541\\s+-\\.57965\\s+1\\.105761")
})
