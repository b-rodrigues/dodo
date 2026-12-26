# Stata 19 Base Reference Manual — net
# https://www.stata.com/manuals/rnet.pdf
#
# Manual content-page examples (query-only; installers are intentionally omitted):
#   net from https://www.stata.com
#   net link sj
#   net cd software
#   net cd sj7-1

test_that("net: manual content-page examples", {
  # Requires live network access to https://www.stata.com and stata-journal.com.
  skip("requires live network access to stata.com (net command not run offline)")
  res <- run_manual_example(
    c(
      "net from https://www.stata.com",
      "net link sj",
      "net cd software",
      "net cd sj7-1"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "https://www\\.stata\\.com/")
  expect_manual_output_match(res, "The Stata Journal")
  expect_manual_output_match(res, "PACKAGES you could -net describe-")
  expect_manual_output_match(res, "https://www\\.stata-journal\\.com/software/sj7-1/")
})
