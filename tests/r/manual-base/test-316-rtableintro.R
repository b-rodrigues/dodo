# Stata 19 Base Reference Manual — tableintro
# https://www.stata.com/manuals/rtableintro.pdf
#
#   table (region) (diabetes)
#   table (region) (diabetes), statistic(percent)
#   table, statistic(mean age height bmi)
#   table () (sex), statistic(mean age height bmi)
#   table (colname) (sex result), command(regress bpsystol age weight)

test_that("tableintro: manual example output", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (region) (diabetes)",
      "table (region) (diabetes), statistic(percent)",
      "table, statistic(mean age height bmi)",
      "table () (sex), statistic(mean age height bmi)",
      "table (colname) (sex result), command(regress bpsystol age weight)"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "NE\\s+1,997\\s+98\\s+2,095")
  expect_manual_output_match(res, "MW\\s+2,648\\s+125\\s+2,773")
  expect_manual_output_match(res, "S\\s+2,692\\s+161\\s+2,853")
  expect_manual_output_match(res, "W\\s+2,513\\s+115\\s+2,628")
  expect_manual_output_match(res, "Total\\s+9,850\\s+499\\s+10,349")
  expect_manual_output_match(res, "NE\\s+19\\.30\\s+0\\.95\\s+20\\.24")
  expect_manual_output_match(res, "MW\\s+25\\.59\\s+1\\.21\\s+26\\.79")
  expect_manual_output_match(res, "S\\s+26\\.01\\s+1\\.56\\s+27\\.57")
  expect_manual_output_match(res, "W\\s+24\\.28\\s+1\\.11\\s+25\\.39")
  expect_manual_output_match(res, "Total\\s+95\\.18\\s+4\\.82\\s+100\\.00")
  expect_manual_output_match(res, "Age \\(years\\)\\s+47\\.57965")
  expect_manual_output_match(res, "Height \\(cm\\)\\s+167\\.6509")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+25\\.5376")
  expect_manual_output_match(res, "Age \\(years\\)\\s+47\\.4238\\s+47\\.72057\\s+47\\.57965")
  expect_manual_output_match(res, "Height \\(cm\\)\\s+174\\.7421\\s+161\\.2393\\s+167\\.6509")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+25\\.50999\\s+25\\.56256\\s+25\\.5376")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.4789361\\s+\\.7735499\\s+\\.6379892")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.3346106\\s+\\.4586108\\s+\\.4069041")
  expect_manual_output_match(res, "Intercept\\s+84\\.08037\\s+61\\.70456\\s+71\\.27096")
})

