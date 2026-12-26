# Stata 19 Data Management Reference Manual — save
# https://www.stata.com/manuals/dsave.pdf
#
# Example 1:
#   describe
#   save hiway
#   describe
#   drop _all
#   describe
#   use hiway
#   describe
#
# Example 2:
#   list in 1/3
#   replace spdlimit=70 in 1
#   describe
#   save hiway            (file hiway.dta already exists, r(602))
#   save, replace

hiway_setup <- c(
  "clear",
  "set obs 39",
  "generate float acc_rate = .",
  "generate float spdlimit = .",
  "generate float acc_pts = .",
  "generate float rate = 1",
  "generate float spdcat = 1",
  "replace acc_rate = 1.61 in 1",
  "replace acc_rate = 1.81 in 2",
  "replace acc_rate = 1.84 in 3",
  "replace spdlimit = 50 in 1",
  "replace spdlimit = 60 in 2",
  "replace spdlimit = 55 in 3",
  "replace acc_pts = 2.2 in 1",
  "replace acc_pts = 6.8 in 2",
  "replace acc_pts = 14 in 3",
  "replace spdcat = 2 in 2/3",
  "label data \"Minnesota Highway Data, 1973\"",
  "label variable acc_rate \"Accident rate\"",
  "label variable spdlimit \"Speed limit\"",
  "label variable acc_pts \"Access points per mile\"",
  "label variable rate \"Accident rate per million vehicle miles\"",
  "label variable spdcat \"Speed limit category\"",
  "label define rcat 1 \"Below 4\"",
  "label define scat 1 \"Above 60\" 2 \"55 to 60\"",
  "label values rate rcat",
  "label values spdcat scat"
)

test_that("dsave: manual example 1 saves, clears, and reloads hiway", {
  res <- run_manual_example(c(
    hiway_setup,
    "describe",
    "save hiway",
    "describe",
    "drop _all",
    "describe",
    "use hiway",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+39")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "Note: Dataset has changed since last saved")
  expect_manual_output_match(res, "file hiway\\.dta saved")
  expect_manual_output_match(res, "Contains data from hiway\\.dta")
  expect_manual_output_match(res, "Minnesota Highway Data, 1973")
  expect_manual_output_match(res, "acc_rate\\s+float\\s+%9\\.0g\\s+Accident rate")
  expect_manual_output_match(res, "rate\\s+float\\s+%9\\.0g\\s+rcat\\s+Accident rate per million vehicle")
  expect_manual_output_match(res, "Observations:\\s+0")
  expect_manual_output_match(res, "Variables:\\s+0")
  expect_manual_output_match(res, "\\(Minnesota Highway Data, 1973\\)")
})

test_that("dsave: manual example 2 lists the first three hiway observations", {
  res <- run_manual_example(c(
    hiway_setup,
    "save hiway",
    "list in 1/3"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\.61\\s+50\\s+2\\.2\\s+Below 4\\s+Above 60")
  expect_manual_output_match(res, "2\\.\\s+1\\.81\\s+60\\s+6\\.8\\s+Below 4\\s+55 to 60")
  expect_manual_output_match(res, "3\\.\\s+1\\.84\\s+55\\s+14\\s+Below 4\\s+55 to 60")
})

test_that("dsave: manual example 2 refuses overwrite then replaces the dataset", {
  res <- run_manual_example(c(
    hiway_setup,
    "save hiway",
    "replace spdlimit=70 in 1",
    "describe",
    "save hiway"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "\\(1 real change made\\)")
  expect_manual_output_match(res, "Note: Dataset has changed since last saved")
  expect_manual_output_match(res, "file hiway\\.dta already exists")
  expect_manual_output_match(res, "r\\(602\\)")

  res2 <- run_manual_example(c(
    hiway_setup,
    "save hiway",
    "replace spdlimit=70 in 1",
    "save, replace",
    "list in 1/3"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "file hiway\\.dta saved")
  expect_manual_output_match(res2, "1\\.\\s+1\\.61\\s+70\\s+2\\.2\\s+Below 4\\s+Above 60")
})
