# Stata 19 Data Management Reference Manual — insobs
# https://www.stata.com/manuals/dinsobs.pdf
#
# Example 1:
#   clear
#   insobs 100        // (100 observations added)
# Example 2:
#   sysuse auto, clear
#   insobs 10         // (10 observations added)
#   sysuse auto, clear
#   insobs 5, before(20) // (5 observations added)

test_that("dinsobs: manual example 1 creates 100 empty observations", {
  res <- run_manual_example(c(
    "clear",
    "insobs 100",
    "display \"N=\" _N"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(100 observations added\\)")
  expect_identical(manual_num(res, "N"), 100)
})

test_that("dinsobs: manual example 2 appends ten observations to auto", {
  res <- run_manual_example(c(
    "use \"auto.dta\", clear",
    "insobs 10",
    "display \"N=\" _N",
    "count if missing(make)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1978 automobile data\\)")
  expect_manual_output_match(res, "\\(10 observations added\\)")
  expect_identical(manual_num(res, "N"), 84)
  expect_manual_output_match(res, "^\\s*10\\s*$")
})

test_that("dinsobs: manual example 2 inserts five observations before observation 20", {
  res <- run_manual_example(c(
    "use \"auto.dta\", clear",
    "insobs 5, before(20)",
    "display \"N=\" _N",
    "count if missing(make)",
    "list make price in 19/25"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(5 observations added\\)")
  expect_identical(manual_num(res, "N"), 79)
  expect_manual_output_match(res, "^\\s*5\\s*$")
  expect_manual_output_match(res, "20\\.\\s+\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "24\\.\\s+\\.\\s+\\.\\s*$")
})

test_that("dinsobs: R oracle confirms auto starts with 74 observations", {
  auto <- manual_read_df("auto")
  expect_equal(nrow(auto), 74L)
  expect_false(anyNA(auto$make))
})
