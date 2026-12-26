# Stata 19 Data Management Reference Manual — count
# https://www.stata.com/manuals/dcount.pdf
#
# Example 1:
#   use "countxmpl.dta"
#   count
#   count if income<0
#   count if sex==3
#   by division: count if sex==3

test_that("dcount: manual example 1 counts observations by condition and division", {
  res <- run_manual_example(
    c(
      "use \"countxmpl.dta\"",
      "count",
      "count if income<0",
      "count if sex==3",
      "by division: count if sex==3"
    ),
    data = c("countxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(trimws(res$lines) == "641"))
  expect_true(any(trimws(res$lines) == "0"))
  expect_true(any(trimws(res$lines) == "1"))
  expect_manual_output_match(res, "division\\s*=\\s*New England")
  expect_manual_output_match(res, "division\\s*=\\s*Mountain")
  expect_manual_output_match(res, "division\\s*=\\s*Pacific")
})

test_that("dcount: R oracle reproduces the manual counts", {
  d <- manual_read_df("countxmpl")
  expect_equal(nrow(d), 641L)
  expect_equal(sum(d$income < 0, na.rm = TRUE), 0L)
  expect_equal(sum(d$sex == 3, na.rm = TRUE), 1L)
  raw <- haven::read_dta(manual_data_path("countxmpl"))
  div_value <- d$division[d$sex == 3]
  div_label <- names(attr(raw$division, "labels"))[
    match(div_value, attr(raw$division, "labels"))
  ]
  expect_equal(div_label, "Pacific")
  expect_equal(nrow(d[d$division == div_value, ]), sum(d$division == div_value))
})
