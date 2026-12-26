# Stata 19 Base Reference Manual — sdtest
# https://www.stata.com/manuals/rsdtest.pdf

test_that("sdtest Ex 1: one-sample test of variance", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sdtest mpg == 5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+variance")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\.\\s+err\\.\\s+Std\\.\\s+dev\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+5\\.785503\\s+19\\.9569\\s+22\\.63769")
  expect_manual_output_match(res, "sd\\s*=\\s*sd\\(mpg\\)\\s+c\\s*=\\s*chi2\\s*=\\s*97\\.7384")
  expect_manual_output_match(res, "H0:\\s*sd\\s*=\\s*5\\s+Degrees\\s+of\\s+freedom\\s+=\\s+73")
  expect_manual_output_match(res, "Ha:\\s*sd\\s*<\\s*5\\s+Ha:\\s*sd\\s*!=\\s*5\\s+Ha:\\s*sd\\s*>\\s*5")
  expect_manual_output_match(res, "Pr\\(C < c\\)\\s*=\\s*0\\.9717")
  expect_manual_output_match(res, "2\\*Pr\\(C > c\\)\\s*=\\s*0\\.0565")
  expect_manual_output_match(res, "Pr\\(C > c\\)\\s*=\\s*0\\.0283")
})

test_that("sdtest Ex 2: variance ratio test using variables", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "sdtest mpg1==mpg2"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variance\\s+ratio\\s+test")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\.\\s+err\\.\\s+Std\\.\\s+dev\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "mpg1\\s+12\\s+21\\s+\\.7881701\\s+2\\.730301\\s+19\\.26525\\s+22\\.73475")
  expect_manual_output_match(res, "mpg2\\s+12\\s+22\\.75\\s+\\.9384465\\s+3\\.250874\\s+20\\.68449\\s+24\\.81551")
  expect_manual_output_match(res, "Combined\\s+24\\s+21\\.875\\s+\\.6264476\\s+3\\.068954\\s+20\\.57909\\s+23\\.17091")
  expect_manual_output_match(res, "ratio\\s*=\\s*sd\\(mpg1\\)\\s*/\\s*sd\\(mpg2\\)\\s+f\\s*=\\s*0\\.7054")
  expect_manual_output_match(res, "H0:\\s*ratio\\s*=\\s*1\\s+Degrees\\s+of\\s+freedom\\s+=\\s+11,\\s*11")
  expect_manual_output_match(res, "Ha:\\s*ratio\\s*<\\s*1\\s+Ha:\\s*ratio\\s*!=\\s*1\\s+Ha:\\s*ratio\\s*>\\s*1")
  expect_manual_output_match(res, "Pr\\(F < f\\)\\s*=\\s*0\\.2862")
  expect_manual_output_match(res, "2\\*Pr\\(F < f\\)\\s*=\\s*0\\.5725")
  expect_manual_output_match(res, "Pr\\(F > f\\)\\s*=\\s*0\\.7138")
})

test_that("sdtest Ex 3a: sdtesti one-sample immediate form", {
  res <- run_manual_example(
    c(
      "sdtesti 75 . 6.5 6"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+variance")
  expect_manual_output_match(res, "Obs\\s+Mean\\s+Std\\.\\s+err\\.\\s+Std\\.\\s+dev\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "x\\s+75\\s+\\.\\s+\\.7505553\\s+6\\.5\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "sd\\s*=\\s*sd\\(x\\)\\s+c\\s*=\\s*chi2\\s*=\\s*86\\.8472")
  expect_manual_output_match(res, "H0:\\s*sd\\s*=\\s*6\\s+Degrees\\s+of\\s+freedom\\s+=\\s+74")
  expect_manual_output_match(res, "Pr\\(C < c\\)\\s*=\\s*0\\.8542")
  expect_manual_output_match(res, "2\\*Pr\\(C > c\\)\\s*=\\s*0\\.2916")
  expect_manual_output_match(res, "Pr\\(C > c\\)\\s*=\\s*0\\.1458")
})

test_that("sdtest Ex 3b: sdtesti two-sample immediate form", {
  res <- run_manual_example(
    c(
      "sdtesti 75 . 6.5 65 . 7.5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variance\\s+ratio\\s+test")
  expect_manual_output_match(res, "x\\s+75\\s+\\.\\s+\\.7505553\\s+6\\.5\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "y\\s+65\\s+\\.\\s+\\.9302605\\s+7\\.5\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "Combined\\s+140\\s+\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "ratio\\s*=\\s*sd\\(x\\)\\s*/\\s*sd\\(y\\)\\s+f\\s*=\\s*0\\.7511")
  expect_manual_output_match(res, "H0:\\s*ratio\\s*=\\s*1\\s+Degrees\\s+of\\s+freedom\\s+=\\s+74,\\s*64")
  expect_manual_output_match(res, "Pr\\(F < f\\)\\s*=\\s*0\\.1172")
  expect_manual_output_match(res, "2\\*Pr\\(F < f\\)\\s*=\\s*0\\.2344")
  expect_manual_output_match(res, "Pr\\(F > f\\)\\s*=\\s*0\\.8828")
})

test_that("sdtest Ex 4: robvar robust tests for equality of variances", {
  res <- run_manual_example(
    c(
      'use "stay.dta", clear',
      "robvar lengthstay, by(sex)"
    ),
    data = c("stay")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Summary\\s+of\\s+Length\\s+of\\s+stay\\s+in\\s+days")
  expect_manual_output_match(res, "Gender\\s+Mean\\s+Std\\.\\s+dev\\.\\s+Freq\\.")
  expect_manual_output_match(res, "Male\\s+9\\.0874434\\s+9\\.7884747\\s+884")
  expect_manual_output_match(res, "Female\\s+8\\.800671\\s+9\\.1081478\\s+894")
  expect_manual_output_match(res, "Total\\s+8\\.9432508\\s+9\\.4509466\\s+1,778")
  expect_manual_output_match(res, "W0\\s*=\\s*0\\.55505315\\s+df\\(1,\\s*1776\\)\\s+Pr\\s*>\\s*F\\s*=\\s*0\\.45635888")
  expect_manual_output_match(res, "W50\\s*=\\s*0\\.42714734\\s+df\\(1,\\s*1776\\)\\s+Pr\\s*>\\s*F\\s*=\\s*0\\.51347664")
  expect_manual_output_match(res, "W10\\s*=\\s*0\\.44577674\\s+df\\(1,\\s*1776\\)\\s+Pr\\s*>\\s*F\\s*=\\s*0\\.50443411")
})
