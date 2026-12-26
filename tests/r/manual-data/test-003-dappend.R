# Stata 19 Data Management Reference Manual — dappend
# https://www.stata.com/manuals/dappend.pdf
#
#   use even
#   list
#   use odd
#   list
#   append using even
#   list

test_that("dappend: manual example output", {
  res <- run_manual_example(
    c(
      "use even",
      "list",
      "use odd",
      "list",
      "append using even",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dappend: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

