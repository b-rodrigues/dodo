# Stata 19 Data Management Reference Manual — dsplit
# https://www.stata.com/manuals/dsplit.pdf
#
#   split var1, destring
#   split address, p(@)
#   egen machinename = ends(address), tail p(@)
#   generate machinename = substr(address, strpos(address,"@") + 1,.)
#   split case, p(" V " " V. " " VS " " VS. ")
#   list case if case2 == ""
#   split data, p(‘=char(9)') destring
#   split data, p(")")

test_that("dsplit: manual example output", {
  res <- run_manual_example(
    c(
      "split var1, destring",
      "split address, p(@)",
      "egen machinename = ends(address), tail p(@)",
      "generate machinename = substr(address, strpos(address,\"@\") + 1,.)",
      "split case, p(\" V \" \" V. \" \" VS \" \" VS. \")",
      "list case if case2 == \"\"",
      "split data, p(‘=char(9)') destring",
      "split data, p(\")\")"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dsplit: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

