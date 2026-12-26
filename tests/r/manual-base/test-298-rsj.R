# Stata 19 Base Reference Manual — sj
# https://www.stata.com/manuals/rsj.pdf
#
# Manual's query examples (install commands are intentionally omitted because
# repository rules prohibit running package installers in tests):
#   net from https://www.stata-journal.com/software/sj12-4
#   net describe st0274

test_that("sj: manual Stata Journal package query", {
  # Requires live network access to https://www.stata-journal.com/software/sj12-4.
  skip("requires live network access to stata-journal.com (net query not run offline)")
  res <- run_manual_example(
    c(
      "net from https://www.stata-journal.com/software/sj12-4",
      "net describe st0274"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "st0274")
  expect_manual_output_match(res, "package st0274|TITLE|DESCRIPTION")
})
