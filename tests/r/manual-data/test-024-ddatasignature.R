# Stata 19 Data Management Reference Manual — datasignature
# https://www.stata.com/manuals/ddatasignature.pdf
#
# Example 1 reports the data signature of the loaded dataset:
#   use "auto.dta"
#   datasignature
# Example 2:
#   datasignature set
#   save, replace
#   datasignature confirm
# Example 3:
#   datasignature set, saving(mycopy)

test_that("datasignature: manual example 1 reports the auto data signature", {
  skip("Stata proprietary datasignature hash format is not documented")
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "datasignature"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "74:12\\(71728\\):3831085005:1395876116")
})

test_that("datasignature: manual example 2 sets and confirms a signature", {
  skip("Stata proprietary datasignature hash format is not documented")
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "datasignature set",
      "save, replace",
      "datasignature confirm"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "74:12\\(71728\\):3831085005:1395876116\\s+\\(data signature set\\)")
  expect_manual_output_match(res, "\\(data unchanged since .*\\)")
})

test_that("datasignature: manual example 3 saves a signature file", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "datasignature set, saving(mycopy)",
      "datasignature confirm using mycopy"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file mycopy\\.dtasig saved")
  expect_manual_output_match(res, "\\(data unchanged since .*\\)")
})

test_that("datasignature: R oracle checks auto dimensions and variable order", {
  d <- manual_read_df("auto")
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
  expect_equal(names(d), c("make", "price", "mpg", "rep78", "headroom", "trunk",
                           "weight", "length", "turn", "displacement",
                           "gear_ratio", "foreign"))
})
