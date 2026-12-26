# Stata 19 Base Reference Manual — netio
# https://www.stata.com/manuals/rnetio.pdf
#
# Manual syntax:
#   set httpproxy {on | off}
#   set httpproxyhost name
#   set httpproxyport #

test_that("netio: proxy settings are reflected by query", {
  res <- run_manual_example(
    c(
      "set httpproxyhost proxy.example.com",
      "set httpproxyport 8080",
      "set httpproxy on",
      "query",
      "set httpproxy off",
      "query",
      'display "NETIO_DONE=1"'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NETIO_DONE"), 1)
  expect_manual_output_match(res, "set httpproxy\\s+on")
  expect_manual_output_match(res, "set httpproxyhost\\s+proxy\\.example\\.com")
  expect_manual_output_match(res, "set httpproxyport\\s+8080")
  expect_manual_output_match(res, "set httpproxy\\s+off")
})
