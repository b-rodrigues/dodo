# Stata 19 Base Reference Manual — vwls
# https://www.stata.com/manuals/rvwls.pdf
#
# Example 1 (vwlsxmpl.dta):
#   use "vwlsxmpl.dta"
#   list
#   regress y x [aweight=s^(-2)]
#   vwls y x, sd(s)
#
# Example 2 (bp.dta):
#   use "bp.dta"
#   table gender race, statistic(mean bp) statistic(sd bp) statistic(freq) nformat(%8.1f)
#   vwls bp gender race
#   regress bp gender race

test_that("vwls: manual example output", {
  res <- run_manual_example(
    c(
      "use \"vwlsxmpl.dta\"",
      "list",
      "regress y x [aweight=s^(-2)]",
      "vwls y x, sd(s)"
    )
    , data = c("vwlsxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+22\\.6310183\\s+1\\s+22\\.6310183\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+\\.193355117\\s+6\\s+\\.032225853\\s+R-squared\\s+=\\s+0\\.9915")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.0370739\\s+26\\.50\\s+0\\.000\\s+\\.8917517\\s+1\\.073185")
  expect_manual_output_match(res, "_cons\\s+\\.1138554\\s+\\.1120078\\s+1\\.02\\s+0\\.349\\s+-\\.1602179\\s+\\.3879288")
  expect_manual_output_match(res, "Variance-weighted least-squares regression\\s+Number of obs\\s*=\\s*8")
  expect_manual_output_match(res, "Goodness-of-fit chi2\\(6\\)\\s*=\\s*0\\.28\\s+Model chi2\\(1\\)\\s*=\\s*33\\.24")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.9996\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.170409\\s+5\\.77\\s+0\\.000\\s+\\.6484728\\s+1\\.316464")
  expect_manual_output_match(res, "_cons\\s+\\.1138554\\s+\\.51484\\s+0\\.22\\s+0\\.825\\s+-\\.8952124\\s+1\\.122923")
})

test_that("vwls: Example 2 grouped categorical bp.dta", {
  res <- run_manual_example(
    c(
      'use "bp.dta"',
      "table gender race, statistic(mean bp) statistic(sd bp) statistic(freq) nformat(%8.1f)",
      "vwls bp gender race",
      "regress bp gender race"
    ),
    data = c("bp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # table output (references/text/rvwls.txt, p. 5)
  expect_manual_output_match(res, "White\\s+Black\\s+Total")
  expect_manual_output_match(res, "Mean\\s+117\\.1\\s+118\\.5\\s+117\\.8")
  expect_manual_output_match(res, "Standard deviation\\s+10\\.3\\s+11\\.6\\s+10\\.9")
  expect_manual_output_match(res, "Frequency\\s+100\\.0\\s+100\\.0\\s+200\\.0")
  expect_manual_output_match(res, "Mean\\s+122\\.1\\s+125\\.8\\s+124\\.0")
  expect_manual_output_match(res, "Standard deviation\\s+10\\.6\\s+15\\.5\\s+13\\.3")
  expect_manual_output_match(res, "Frequency\\s+100\\.0\\s+100\\.0\\s+200\\.0")
  expect_manual_output_match(res, "Mean\\s+119\\.6\\s+122\\.2\\s+120\\.9")
  expect_manual_output_match(res, "Standard deviation\\s+10\\.7\\s+14\\.1\\s+12\\.6")
  expect_manual_output_match(res, "Frequency\\s+200\\.0\\s+200\\.0\\s+400\\.0")

  # vwls bp gender race (references/text/rvwls.txt, p. 5)
  expect_manual_output_match(res, "Variance-weighted least-squares regression\\s+Number of obs\\s*=\\s*400")
  expect_manual_output_match(res, "Goodness-of-fit chi2\\(1\\)\\s*=\\s*0\\.88\\s+Model chi2\\(2\\)\\s*=\\s*27\\.11")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.3486\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "gender\\s+5\\.876522\\s+1\\.170241\\s+5\\.02\\s+0\\.000\\s+3\\.582892\\s+8\\.170151")
  expect_manual_output_match(res, "race\\s+2\\.372818\\s+1\\.191683\\s+1\\.99\\s+0\\.046\\s+\\.0371631\\s+4\\.708473")
  expect_manual_output_match(res, "_cons\\s+116\\.6486\\s+\\.9296297\\s+125\\.48\\s+0\\.000\\s+114\\.8266\\s+118\\.4707")

  # regress bp gender race (references/text/rvwls.txt, p. 5)
  expect_manual_output_match(res, "F\\(2,\\s*397\\)\\s*=\\s*15\\.24")
  expect_manual_output_match(res, "Model\\s+4485\\.66639\\s+2\\s+2242\\.83319\\s+Prob\\s+>\\s+F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Residual\\s+58442\\.7305\\s+397\\s+147\\.210908\\s+R-squared\\s*=\\s*0\\.0713")
  expect_manual_output_match(res, "Adj\\s+R-squared\\s*=\\s*0\\.0666")
  expect_manual_output_match(res, "Total\\s+62928\\.3969\\s+399\\s+157\\.71528\\s+Root\\s+MSE\\s*=\\s*12\\.133")
  expect_manual_output_match(res, "gender\\s+6\\.1775\\s+1\\.213305\\s+5\\.09\\s+0\\.000\\s+3\\.792194\\s+8\\.562806")
  expect_manual_output_match(res, "race\\s+2\\.5875\\s+1\\.213305\\s+2\\.13\\s+0\\.034\\s+\\.2021938\\s+4\\.972806")
  expect_manual_output_match(res, "_cons\\s+116\\.4862\\s+1\\.050753\\s+110\\.86\\s+0\\.000\\s+114\\.4205\\s+118\\.552")
})

