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
#
# Example 2:
#   sureg (price foreign mpg displ) (weight foreign length), corr
#   regress price foreign mpg displ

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

test_that("sureg: manual example 2 output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sureg (price foreign mpg displ) (weight foreign length), corr",
      "regress price foreign mpg displ"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # sureg (price foreign mpg displ) (weight foreign length), corr
  expect_manual_output_match(res, "Seemingly unrelated regression")
  expect_manual_output_match(res, "price\\s+74\\s+3\\s+2165\\.321\\s+0\\.4537\\s+49\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+74\\s+2\\s+245\\.2916\\s+0\\.8990\\s+661\\.84\\s+0\\.0000")
  expect_manual_output_match(res, "foreign\\s+3058\\.25\\s+685\\.7357\\s+4\\.46\\s+0\\.000\\s+1714\\.233\\s+4402\\.267")
  expect_manual_output_match(res, "mpg\\s+-104\\.9591\\s+58\\.47209\\s+-1\\.80\\s+0\\.073\\s+-219\\.5623\\s+9\\.644042")
  expect_manual_output_match(res, "displacement\\s+18\\.18098\\s+4\\.286372\\s+4\\.24\\s+0\\.000\\s+9\\.779842\\s+26\\.58211")
  expect_manual_output_match(res, "_cons\\s+3904\\.336\\s+1966\\.521\\s+1\\.99\\s+0\\.047\\s+50\\.0263\\s+7758\\.645")
  expect_manual_output_match(res, "foreign\\s+-147\\.3481\\s+75\\.44314\\s+-1\\.95\\s+0\\.051\\s+-295\\.2139\\s+\\.517755")
  expect_manual_output_match(res, "length\\s+30\\.94905\\s+1\\.539895\\s+20\\.10\\s+0\\.000\\s+27\\.93091\\s+33\\.96718")
  expect_manual_output_match(res, "_cons\\s+-2753\\.064\\s+303\\.9336\\s+-9\\.06\\s+0\\.000\\s+-3348\\.763\\s+-2157\\.365")
  expect_manual_output_match(res, "weight\\s+0\\.3285\\s+1\\.0000")
  expect_manual_output_match(
    res,
    "Breusch-Pagan\\s+test\\s+of\\s+independence:\\s*chi2\\(1\\)\\s*=\\s*7\\.984,\\s*Pr\\s*=\\s*0\\.0047"
  )

  # regress price foreign mpg displ
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*70\\)\\s*=\\s*20\\.13")
  expect_manual_output_match(res, "Model\\s+294104790\\s+3\\s+98034929\\.9\\s+Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Residual\\s+340960606\\s+70\\s+4870865\\.81\\s+R-squared\\s*=\\s*0\\.4631")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.4401")
  expect_manual_output_match(res, "Total\\s+635065396\\s+73\\s+8699525\\.97\\s+Root MSE\\s*=\\s*2207")
  expect_manual_output_match(res, "foreign\\s+3545\\.484\\s+712\\.7763\\s+4\\.97\\s+0\\.000\\s+2123\\.897\\s+4967\\.072")
  expect_manual_output_match(res, "mpg\\s+-98\\.88559\\s+63\\.17063\\s+-1\\.57\\s+0\\.122\\s+-224\\.8754\\s+27\\.10426")
  expect_manual_output_match(res, "displacement\\s+22\\.40416\\s+4\\.634239\\s+4\\.83\\s+0\\.000\\s+13\\.16146\\s+31\\.64686")
  expect_manual_output_match(res, "_cons\\s+2796\\.91\\s+2137\\.873\\s+1\\.31\\s+0\\.195\\s+-1466\\.943\\s+7060\\.763")
})
