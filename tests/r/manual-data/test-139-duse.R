# Stata 19 Data Management Reference Manual — use
# https://www.stata.com/manuals/duse.pdf
#
# Example 1:
#   use hiway
#   (Minnesota Highway Data, 1973)
#
# Example 2:
#   replace spdlimit=70 in 1
#   use accident             (no; dataset in memory has changed since last saved, r(4))
#   save hiway, replace
#   use accident
#   (Minnesota accident data)
#
# Example 3:
#   use ln_wage grade age tenure race using nlswork
#   describe
#
# Example 4:
#   use union
#   (NLS Women 14-24 in 1968)

use_fixtures <- c(
  "clear",
  "set obs 2",
  "generate float spdlimit = 50",
  "replace spdlimit = 60 in 2",
  "label data \"Minnesota Highway Data, 1973\"",
  "label variable spdlimit \"Speed limit\"",
  "save hiway, replace",
  "clear",
  "set obs 3",
  "generate byte x = 1",
  "label data \"Minnesota accident data\"",
  "save accident, replace",
  "clear"
)

test_that("duse: manual example 1 uses hiway and shows its data label", {
  res <- run_manual_example(c(
    use_fixtures,
    "use hiway"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Minnesota Highway Data, 1973\\)")
})

test_that("duse: manual example 2 refuses to discard unsaved changes", {
  res <- run_manual_example(c(
    use_fixtures,
    "use hiway",
    "replace spdlimit=70 in 1",
    "use accident"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "\\(1 real change made\\)")
  expect_manual_output_match(res, "no; dataset in memory has changed since last saved")
  expect_manual_output_match(res, "r\\(4\\)")
})

test_that("duse: manual example 2 saves then uses accident", {
  res <- run_manual_example(c(
    use_fixtures,
    "use hiway",
    "replace spdlimit=70 in 1",
    "save hiway, replace",
    "use accident"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file hiway\\.dta saved")
  expect_manual_output_match(res, "\\(Minnesota accident data\\)")
})

test_that("duse: manual example 3 loads only selected nlswork variables", {
  res <- run_manual_example(
    c(
      "use ln_wage grade age tenure race using \"nlswork.dta\"",
      "describe"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "National Longitudinal Survey of Young Women")
  expect_manual_output_match(res, "Observations:\\s+28,534")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "age\\s+byte\\s+%8\\.0g\\s+Age in current year")
  expect_manual_output_match(res, "race\\s+byte\\s+%8\\.0g\\s+racelbl\\s+Race")
  expect_manual_output_match(res, "grade\\s+byte\\s+%8\\.0g\\s+Current grade completed")
  expect_manual_output_match(res, "tenure\\s+float\\s+%9\\.0g\\s+Job tenure, in years")
  expect_manual_output_match(res, "ln_wage\\s+float\\s+%9\\.0g\\s+ln\\(wage/GNP deflator\\)")
})

test_that("duse: manual example 4 uses the union dataset label", {
  res <- run_manual_example(
    "use \"union.dta\"",
    data = c("union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(NLS Women 14-24 in 1968\\)")
})

test_that("duse: R oracle confirms the selected nlswork variables and labels", {
  d <- haven::read_dta(manual_data_path("nlswork"))
  expect_equal(nrow(d), 28534L)
  expect_equal(sum(c("ln_wage", "grade", "age", "tenure", "race") %in% names(d)), 5L)
  expect_match(attr(d$age, "label"), "Age in current year")
  expect_match(attr(d$ln_wage, "label"), "ln\\(wage/GNP deflator\\)")
  expect_equal(attr(d$race, "label"), "Race")
})
