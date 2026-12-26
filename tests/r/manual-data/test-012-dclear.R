# Stata 19 Data Management Reference Manual — clear
# https://www.stata.com/manuals/dclear.pdf
#
# Example 1:
#   use "bpwide.dta"
#   list in 1/5
#   replace bp_after = 145 in 3
#   clear
#   use "bpwide.dta"

test_that("dclear: manual example 1 lists, replaces, clears, and reloads", {
  res <- run_manual_example(
    c(
      "use \"bpwide.dta\"",
      "list in 1/5",
      "replace bp_after = 145 in 3",
      "clear",
      "use \"bpwide.dta\""
    ),
    data = c("bpwide")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+Male\\s+30-45\\s+143\\s+153")
  expect_manual_output_match(res, "2\\.\\s+2\\s+Male\\s+30-45\\s+163\\s+170")
  expect_manual_output_match(res, "3\\.\\s+3\\s+Male\\s+30-45\\s+153\\s+168")
  expect_manual_output_match(res, "4\\.\\s+4\\s+Male\\s+30-45\\s+153\\s+142")
  expect_manual_output_match(res, "5\\.\\s+5\\s+Male\\s+30-45\\s+146\\s+141")
  expect_manual_output_match(res, "\\(1\\s+real\\s+change\\s+made\\)")
})

test_that("dclear: R oracle validates the bpwide manual example rows", {
  d <- as.data.frame(haven::read_dta(manual_data_path("bpwide")))
  expect_equal(nrow(d), 120L)
  expect_equal(ncol(d), 5L)
  expect_equal(names(d), c("patient", "sex", "agegrp", "bp_before", "bp_after"))
  expect_equal(d$patient[1:5], 1:5)
  expect_equal(d$bp_before[1:5], c(143, 163, 153, 153, 146))
  expect_equal(d$bp_after[1:5], c(153, 170, 168, 142, 141))
})
