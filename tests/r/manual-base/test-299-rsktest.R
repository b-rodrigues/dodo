# Stata 19 Base Reference Manual — sktest
# https://www.stata.com/manuals/rsktest.pdf
#
#   use "auto.dta"
#   sktest mpg trunk
#   summarize trunk, detail

test_that("sktest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sktest mpg trunk",
      "summarize trunk, detail"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+0\\.0015\\s+0\\.0804\\s+10\\.95\\s+0\\.0042")
  expect_manual_output_match(res, "trunk\\s+74\\s+0\\.9115\\s+0\\.0445\\s+4\\.19\\s+0\\.1228")
})

