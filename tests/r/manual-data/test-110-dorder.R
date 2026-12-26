# Stata 19 Data Management Reference Manual — order
# https://www.stata.com/manuals/dorder.pdf
#
# Example:
#   use "auto4.dta"
#   describe
#   order make mpg
#   describe
#   order length, last
#   describe
#   order _all, alphabetic
#   describe

describe_var_names <- function(res) {
  lines <- res$lines
  hits <- grep("^\\s*(make|mpg|price|weight|length|rep78)\\s{2,}", lines, value = TRUE)
  trimws(sub("^\\s*(\\S+).*", "\\1", hits))
}

test_that("dorder: manual example starts with auto4 in its original order", {
  res <- run_manual_example(
    c("use \"auto4.dta\"", "describe"),
    data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_names(res),
               c("price", "weight", "mpg", "make", "length", "rep78"))

  res2 <- run_manual_example(
    c("use \"auto4.dta\"", "order make mpg", "describe"),
    data = c("auto4")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(describe_var_names(res2),
               c("make", "mpg", "price", "weight", "length", "rep78"))
})

test_that("dorder: manual example moves length last", {
  res <- run_manual_example(
    c("use \"auto4.dta\"", "order make mpg", "order length, last", "describe"),
    data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_names(res),
               c("make", "mpg", "price", "weight", "rep78", "length"))
})

test_that("dorder: manual example alphabetizes all variables", {
  res <- run_manual_example(
    c("use \"auto4.dta\"", "order _all, alphabetic", "describe"),
    data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_names(res),
               c("length", "make", "mpg", "price", "rep78", "weight"))
})

test_that("dorder: manual full sequence runs and ends alphabetically", {
  res <- run_manual_example(
    c(
      "use \"auto4.dta\"",
      "describe",
      "order make mpg",
      "describe",
      "order length, last",
      "describe",
      "order _all, alphabetic",
      "describe"
    ),
    data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "length\\s+int\\s+%8\\.0g")
})

test_that("dorder: R oracle confirms auto4 variables", {
  d <- manual_read_df("auto4")
  expect_equal(nrow(d), 74L)
  expect_equal(names(d), c("price", "weight", "mpg", "make", "length", "rep78"))
})
