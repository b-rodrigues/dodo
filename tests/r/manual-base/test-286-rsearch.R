# Stata 19 Base Reference Manual — search
# https://www.stata.com/manuals/rsearch.pdf
#
# Manual examples:
#   search random effect, net
#   search Salgado-Ugarte, author
#   search [U], entry
#   search sj-1-1, entry
#   search rc 131
#   search error, entry

test_that("search: manual example searches", {
  # Requires live network access to the stata.com web search index.
  skip("requires live network access to stata.com (search not run offline)")
  res <- run_manual_example(
    c(
      "search random effect, net",
      "search Salgado-Ugarte, author",
      "search [U], entry",
      "search sj-1-1, entry",
      "search rc 131",
      "search error, entry"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Search of web resources from Stata and other users")
  expect_manual_output_match(res, "\\(end of search\\)")
  expect_manual_output_match(res, "\\[P\\]\\s+error\\s+.*Return code 131")
  expect_manual_output_match(res, "not possible with test;")
  expect_manual_output_match(res, "Use testnl\\.")
})
