# Stata 19 Data Management Reference Manual — append
# https://www.stata.com/manuals/dappend.pdf
#
# Example 1:
#   use even
#   list
#   use odd
#   list
#   append using even
#   list

test_that("dappend: manual example 1 appends the odd and even datasets", {
  res <- run_manual_example(
    c(
      "use even",
      "list",
      "use odd",
      "list",
      "append using even",
      "list"
    ),
    data = c("even", "odd")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "even\\s+number|number\\s+even")
  expect_manual_output_match(res, "odd\\s+number|number\\s+odd")
  expect_manual_output_match(res, "6\\.\\s+6\\s+\\.\\s+12")
  expect_manual_output_match(res, "7\\.\\s+7\\s+\\.\\s+14")
  expect_manual_output_match(res, "8\\.\\s+8\\s+\\.\\s+16")
})

test_that("dappend: R oracle reproduces the appended manual table", {
  even <- manual_read_df("even")
  odd <- manual_read_df("odd")
  expect_equal(even$number, c(6, 7, 8))
  expect_equal(even$even, c(12, 14, 16))
  expect_equal(odd$number, 1:5)
  expect_equal(odd$odd, c(1, 3, 5, 7, 9))

  merged <- merge(
    data.frame(number = odd$number, odd = odd$odd),
    data.frame(number = even$number, even = even$even),
    by = "number", all = TRUE, sort = TRUE
  )
  merged <- merged[order(merged$number), ]
  expect_equal(merged$number, 1:8)
  expect_equal(merged$odd, c(1, 3, 5, 7, 9, NA, NA, NA))
  expect_equal(merged$even, c(NA, NA, NA, NA, NA, 12, 14, 16))
})
