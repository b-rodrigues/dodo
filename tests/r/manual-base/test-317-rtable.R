# Stata 19 Base Reference Manual — table
# https://www.stata.com/manuals/rtable.pdf
#
#   use "auto.dta"
#   table () rep78, statistic(min mpg) statistic(max mpg)
#   table (result) (rep78), statistic(min mpg) statistic(max mpg)
#   table rep78, statistic(mean mpg price)
#   table (rep78) (var), statistic(mean mpg price)
#   table (colname) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)
#   table (colname statcmd) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)

test_that("table: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "table () rep78, statistic(min mpg) statistic(max mpg)",
      "table (result) (rep78), statistic(min mpg) statistic(max mpg)",
      "table rep78, statistic(mean mpg price)",
      "table (rep78) (var), statistic(mean mpg price)",
      "table (colname) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)",
      "table (colname statcmd) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Minimum value\\s+18\\s+14\\s+12\\s+14\\s+17\\s+12")
  expect_manual_output_match(res, "Maximum value\\s+24\\s+24\\s+29\\s+30\\s+41\\s+41")
  expect_manual_output_match(res, "1\\s+21\\s+4564\\.5")
  expect_manual_output_match(res, "2\\s+19\\.125\\s+5967\\.625")
  expect_manual_output_match(res, "3\\s+19\\.43333\\s+6429\\.233")
  expect_manual_output_match(res, "4\\s+21\\.66667\\s+6071\\.5")
  expect_manual_output_match(res, "5\\s+27\\.36364\\s+5913")
  expect_manual_output_match(res, "Total\\s+21\\.28986\\s+6146\\.043")
  expect_manual_output_match(res, "regress mpg turn trunk\\s+-\\.7610113")
  expect_manual_output_match(res, "Mean\\s+39\\.64865")
  expect_manual_output_match(res, "regress mpg turn trunk\\s+-\\.3161825")
  expect_manual_output_match(res, "Mean\\s+13\\.75676")
  expect_manual_output_match(res, "regress mpg turn trunk\\s+55\\.82001")
})

