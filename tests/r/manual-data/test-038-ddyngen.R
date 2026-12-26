# Stata 19 Data Management Reference Manual — dyngen
# https://www.stata.com/manuals/ddyngen.pdf
#
# Data used by the examples:
#   input time x1 x2
#   1 3 1
#   2 4 4
#   3 5 2
#   4 5 1
#   5 2 1
#   end
# Example 1:
#   generate d1=x1
#   generate d2=x2
#   summarize d1 d2
#   dyngen {
#       update d1 = .4*d1 + .1*d2[_n-1], missval(3.8)
#       update d2 = .2*d1[_n-1] + .3*d2[_n-1], missval(1.8)
#   }
#   list x1 x2 d*

dyngen_data <- c(
  "input time x1 x2",
  "1 3 1",
  "2 4 4",
  "3 5 2",
  "4 5 1",
  "5 2 1",
  "end"
)

test_that("ddyngen: manual example 1 updates coupled variables observation by observation", {
  res <- run_manual_example(
    c(
      dyngen_data,
      "generate d1=x1",
      "generate d2=x2",
      "summarize d1 d2",
      "dyngen {",
      "    update d1 = .4*d1 + .1*d2[_n-1], missval(3.8)",
      "    update d2 = .2*d1[_n-1] + .3*d2[_n-1], missval(1.8)",
      "}",
      "list x1 x2 d*"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "d1\\s+5\\s+3\\.8\\s+1\\.30384\\s+2\\s+5")
  expect_manual_output_match(res, "d2\\s+5\\s+1\\.8\\s+1\\.30384\\s+1\\s+4")
  expect_manual_output_match(res, "1\\.\\s+3\\s+1\\s+3\\.8\\s+1\\.8")
  expect_manual_output_match(res, "2\\.\\s+4\\s+4\\s+1\\.78\\s+1\\.3")
  expect_manual_output_match(res, "3\\.\\s+5\\s+2\\s+2\\.13\\s+\\.746")
  expect_manual_output_match(res, "4\\.\\s+5\\s+1\\s+2\\.0746\\s+\\.6498")
  expect_manual_output_match(res, "5\\.\\s+2\\s+1\\s+\\.86498\\s+\\.60986")
})

test_that("ddyngen: R oracle reproduces the manual dyngen recursion", {
  x1 <- c(3, 4, 5, 5, 2)
  x2 <- c(1, 4, 2, 1, 1)
  d1 <- x1
  d2 <- x2
  for (i in seq_along(x1)) {
    new_d1 <- if (i == 1L) 3.8 else 0.4 * d1[i] + 0.1 * d2[i - 1L]
    new_d2 <- if (i == 1L) 1.8 else 0.2 * d1[i - 1L] + 0.3 * d2[i - 1L]
    d1[i] <- new_d1
    d2[i] <- new_d2
  }
  expect_equal(d1, c(3.8, 1.78, 2.13, 2.0746, 0.86498), tolerance = 1e-10)
  expect_equal(d2, c(1.8, 1.3, 0.746, 0.6498, 0.60986), tolerance = 1e-10)
})
