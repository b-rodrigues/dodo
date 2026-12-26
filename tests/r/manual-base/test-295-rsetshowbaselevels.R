# Stata 19 Base Reference Manual — setshowbaselevels
# https://www.stata.com/manuals/rsetshowbaselevels.pdf
#
#   use "cholesterol2.dta", clear
#   generate x = race
#   regress chol race##agegrp x
#   set showemptycells off
#   set showomitted off
#   set showbaselevels all
#   regress chol race##agegrp x
#   set showemptycells
#   set showomitted
#   set showbaselevels
#   regress chol race##agegrp x

test_that("setshowbaselevels: manual example output", {
  res <- run_manual_example(
    c(
      'use "cholesterol2.dta", clear',
      "generate x = race",
      "regress chol race##agegrp x",
      "set showemptycells off",
      "set showomitted off",
      "set showbaselevels all",
      "regress chol race##agegrp x",
      "set showemptycells",
      "set showomitted",
      "set showbaselevels",
      "regress chol race##agegrp x"
    ),
    data = c("cholesterol2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+15751\\.6113\\s+13\\s+1211\\.66241\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+5022\\.71559\\s+56\\s+89\\.6913498\\s+R-squared\\s+=\\s+0\\.7582")
  expect_manual_output_match(res, "White\\s+12\\.84185\\s+5\\.989703\\s+2\\.14\\s+0\\.036\\s+\\.8430383\\s+24\\.84067")
  expect_manual_output_match(res, "Other\\s+-\\.167627\\s+5\\.989703\\s+-0\\.03\\s+0\\.978\\s+-12\\.16644\\s+11\\.83119")
  expect_equal(sum(grepl("White#20[–-]29\\s+0\\s+\\(empty\\)", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("\\bx\\s+0\\s+\\(omitted\\)", res$lines)), 2L, info = res$output)
  expect_equal(sum(grepl("Black\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("^\\s*10[–-]19\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
  expect_equal(sum(grepl("Black#10[–-]19\\s+0\\s+\\(base\\)", res$lines)), 1L, info = res$output)
})
