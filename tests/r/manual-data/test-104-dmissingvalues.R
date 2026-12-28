# Stata 19 Data Management Reference Manual — Missing values quick reference
# https://www.stata.com/manuals/dmissingvalues.pdf
#
# The manual defines the numeric missing ordering
#   all nonmissing numbers < . < .a < .b < ... < .z
# and shows:
#   list if age > 60 & age < .
#   list if age >= .

test_that("dmissingvalues: manual defines the extended missing value ordering", {
  res <- run_manual_example(c(
    "display \"DOT_LT_A=\" (. < .a)",
    "display \"A_LT_B=\" (.a < .b)",
    "display \"Z_LT_NUM=\" (.z < 60)",
    "display \"NUM_LT_DOT=\" (60 < .)",
    "display \"MISSING_A=\" missing(.a)",
    "display \"MISSING_STR=\" missing(\"\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "DOT_LT_A"), 1)
  expect_identical(manual_num(res, "A_LT_B"), 1)
  expect_identical(manual_num(res, "Z_LT_NUM"), 0)
  expect_identical(manual_num(res, "NUM_LT_DOT"), 1)
  expect_identical(manual_num(res, "MISSING_A"), 1)
  expect_identical(manual_num(res, "MISSING_STR"), 1)
})

test_that("dmissingvalues: manual examples filter missing values correctly", {
  res_lt <- run_manual_example(
    c(
      "clear",
      "input age",
      "59",
      "60",
      "61",
      ".",
      ".a",
      "end",
      "list if age > 60 & age < ."
    )
  )
  on.exit(unlink(res_lt$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_lt$status, 0L, info = res_lt$output)
  # age > 60 includes 61 and all missing values, but age < . excludes missing.
  expect_manual_output_match(res_lt, "3\\.\\s+61\\s*$")
  expect_manual_output_no_match(res_lt, "4\\.\\s+\\.")
  expect_manual_output_no_match(res_lt, "5\\.\\s+\\.a")

  res_ge <- run_manual_example(
    c(
      "clear",
      "input age",
      "59",
      "60",
      "61",
      ".",
      ".a",
      "end",
      "list if age >= ."
    )
  )
  on.exit(unlink(res_ge$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_ge$status, 0L, info = res_ge$output)
  # age >= . selects the sysmiss and extended missing observations.
  expect_manual_output_match(res_ge, "4\\.\\s+\\.")
  expect_manual_output_match(res_ge, "5\\.\\s+\\.a")
})

test_that("dmissingvalues: R oracle documents the missing value encodings", {
  d <- manual_read_df("auto")
  expect_equal(sum(is.na(d$rep78)), 5L)
  expect_true(is.numeric(d$rep78))
})
