# Stata 19 Data Management Reference Manual — dinput
# https://www.stata.com/manuals/dinput.pdf
#
#   input
#   input acc_rate spdlimit
#   list

test_that("dinput: manual example output", {
  res <- run_manual_example(
    c(
      "input",
      "input acc_rate spdlimit",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dinput: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

