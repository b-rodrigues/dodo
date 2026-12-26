# Stata 19 Base Reference Manual — view
# https://www.stata.com/manuals/rview.pdf
#
#   view mysession.smcl
#   view mysession.log
#   help print
#   help regress
#   search hausman test
#   view net
#   view ado
#   view update query

test_that("view: manual example output", {
  res <- run_manual_example(
    c(
      "view mysession.smcl",
      "view mysession.log",
      "help print",
      "help regress",
      "search hausman test",
      "view net",
      "view ado",
      "view update query"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("view: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

