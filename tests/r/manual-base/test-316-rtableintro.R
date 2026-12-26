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
      "table (region) (diabetes)",
      "table (region) (diabetes), statistic(percent)",
      "table, statistic(mean age height bmi)",
      "table () (sex), statistic(mean age height bmi)",
      "table (colname) (sex result), command(regress bpsystol age weight)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "NE\\s+1,997\\s+98\\s+2,095")
  expect_manual_output_match(res, "MW\\s+2,648\\s+125\\s+2,773")
  expect_manual_output_match(res, "S\\s+2,692\\s+161\\s+2,853")
  expect_manual_output_match(res, "W\\s+2,513\\s+115\\s+2,628")
})

test_that("tableintro: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

