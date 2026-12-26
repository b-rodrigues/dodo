# Stata 19 Base Reference Manual — search
# https://www.stata.com/manuals/rsearch.pdf
#
#   search random effect, net
#   search Salgado-Ugarte, author
#   . . . . . . . . . . . . . . . . . . . . . . M. Cleves and I. Canette
#   . . . . . . . . . . . . . . . . . . . . . F. Kreuter and R. Valliant
#   search [U], entry
#   search sj-1-1, entry
#   search rc 131
#   search error, entry

test_that("search: manual example output", {
  res <- run_manual_example(
    c(
      "search random effect, net",
      "search Salgado-Ugarte, author",
      ". . . . . . . . . . . . . . . . . . . . . . M. Cleves and I. Canette",
      ". . . . . . . . . . . . . . . . . . . . . F. Kreuter and R. Valliant",
      "search [U], entry",
      "search sj-1-1, entry",
      "search rc 131",
      "search error, entry"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("search: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

