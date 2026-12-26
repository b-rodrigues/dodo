# Stata 19 Data Management Reference Manual — expand
# https://www.stata.com/manuals/dexpand.pdf
#
# Example 1:
#   use "expandxmpl.dta"
#   list
#   expand n
#   list

test_that("dexpand: manual example 1 replicates observations according to n", {
  res <- run_manual_example(
    c(
      "use \"expandxmpl.dta\"",
      "list",
      "expand n",
      "list"
    ),
    data = c("expandxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+-1\\s+1")
  expect_manual_output_match(res, "5\\.\\s+3\\s+5")
  expect_manual_output_match(res, "6\\.\\s+2\\s+4")
  expect_manual_output_match(res, "7\\.\\s+3\\s+5")
  expect_manual_output_match(res, "8\\.\\s+3\\s+5")
})

test_that("dexpand: R oracle reproduces the expanded row counts", {
  d <- manual_read_df("expandxmpl")
  expect_equal(nrow(d), 5L)
  expect_equal(d$n, c(-1, 0, 1, 2, 3))
  expect_equal(d$x, 1:5)
  # expand keeps one copy when n <= 1 and adds n-1 replications otherwise.
  extra <- ifelse(d$n > 1, d$n - 1, 0)
  expect_equal(sum(extra), 3L)
  expect_equal(c(d$x, rep(d$x, extra)), c(1, 2, 3, 4, 5, 4, 5, 5))
})
