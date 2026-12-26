# Stata 19 Base Reference Manual — ssc
# https://www.stata.com/manuals/rssc.pdf
#
# Manual Example 1 query commands (install/uninstall/copy are intentionally
# omitted because repository rules prohibit running package installers):
#   ssc hot
#   ssc hot, n(20)
#   ssc hot, author(baum)
#   ssc describe i

test_that("ssc: manual hot and describe examples", {
  # Requires live network access to the SSC archive (Boston College / RePEc).
  skip("requires live network access to SSC archive (ssc command not run offline)")
  res <- run_manual_example(
    c(
      "ssc hot",
      "ssc hot, n(20)",
      "ssc hot, author(baum)",
      "ssc describe i"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Top 10 packages at SSC")
  expect_manual_output_match(res, "Rank\\s+# hits\\s+Package")
  expect_manual_output_match(res, "^\\s*1\\.\\s+\\d+\\s+\\S+")
  expect_manual_output_match(res, "Top 20 packages at SSC")
  expect_manual_output_match(res, "Top 10 packages at SSC by author Baum")
  expect_manual_output_match(res, "ivreg2")
  expect_manual_output_match(res, "PACKAGES you could -net describe-")
})
