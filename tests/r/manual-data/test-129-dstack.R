# Stata 19 Data Management Reference Manual — stack
# https://www.stata.com/manuals/dstack.pdf
#
# Example 1: stack a b c d, into(e f) clear
# Example 2: stack a b a c, into(a bc) clear  (or group(2))
# Example 3: stack a b c d, into(e f) clear wide
# Example 4: stack a b a c, into(a bc) clear wide

test_that("dstack: manual example 1 stacks a b and c d into e f", {
  res <- run_manual_example(
    c(
      "use \"stackxmpl.dta\"",
      "list",
      "stack a b c d, into(e f) clear",
      "list"
    ),
    data = c("stackxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+2\\s+3\\s+4")
  expect_manual_output_match(res, "2\\.\\s+5\\s+6\\s+7\\s+8")
  expect_manual_output_match(res, "_stack\\s+e\\s+f")
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+2\\s*$")
  expect_manual_output_match(res, "2\\.\\s+1\\s+5\\s+6\\s*$")
  expect_manual_output_match(res, "3\\.\\s+2\\s+3\\s+4\\s*$")
  expect_manual_output_match(res, "4\\.\\s+2\\s+7\\s+8\\s*$")
})

test_that("dstack: manual example 2 stacks repeated variables", {
  res <- run_manual_example(
    c(
      "use \"stackxmpl.dta\", clear",
      "stack a b a c, into(a bc) clear",
      "list"
    ),
    data = c("stackxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+2\\s*$")
  expect_manual_output_match(res, "2\\.\\s+1\\s+5\\s+6\\s*$")
  expect_manual_output_match(res, "3\\.\\s+2\\s+1\\s+3\\s*$")
  expect_manual_output_match(res, "4\\.\\s+2\\s+5\\s+7\\s*$")

  res2 <- run_manual_example(
    c(
      "use \"stackxmpl.dta\", clear",
      "stack a b a c, group(2) clear",
      "list"
    ),
    data = c("stackxmpl")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "_stack\\s+a\\s+b")
  expect_manual_output_match(res2, "4\\.\\s+2\\s+5\\s+7\\s*$")
})

test_that("dstack: manual example 3 wide keeps original variables", {
  res <- run_manual_example(
    c(
      "use \"stackxmpl.dta\", clear",
      "stack a b c d, into(e f) clear wide",
      "list"
    ),
    data = c("stackxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_stack\\s+e\\s+f\\s+a\\s+b\\s+c\\s+d")
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+2\\s+1\\s+2\\s+\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "2\\.\\s+1\\s+5\\s+6\\s+5\\s+6\\s+\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "3\\.\\s+2\\s+3\\s+4\\s+\\.\\s+\\.\\s+3\\s+4\\s*$")
  expect_manual_output_match(res, "4\\.\\s+2\\s+7\\s+8\\s+\\.\\s+\\.\\s+7\\s+8\\s*$")
})

test_that("dstack: manual example 4 wide with repeated names", {
  res <- run_manual_example(
    c(
      "use \"stackxmpl.dta\", clear",
      "stack a b a c, into(a bc) clear wide",
      "list"
    ),
    data = c("stackxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_stack\\s+a\\s+bc\\s+b\\s+c")
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+2\\s+2\\s+\\.\\s*$")
  expect_manual_output_match(res, "2\\.\\s+1\\s+5\\s+6\\s+6\\s+\\.\\s*$")
  expect_manual_output_match(res, "3\\.\\s+2\\s+1\\s+3\\s+\\.\\s+3\\s*$")
  expect_manual_output_match(res, "4\\.\\s+2\\s+5\\s+7\\s+\\.\\s+7\\s*$")
})

test_that("dstack: R oracle confirms stackxmpl values", {
  d <- manual_read_df("stackxmpl")
  expect_equal(as.vector(t(as.matrix(d[, c("a", "b", "c", "d")]))), 1:8)
})
