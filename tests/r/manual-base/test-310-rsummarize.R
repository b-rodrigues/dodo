# Stata 19 Base Reference Manual — summarize
# https://www.stata.com/manuals/rsummarize.pdf
#
#   use "auto2.dta", clear
#   summarize mpg
#   summarize, separator(4)

test_that("summarize: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "summarize mpg",
      "summarize, separator(4)"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+5\\.785503\\s+12\\s+41")
  expect_manual_output_match(res, "make\\s+0")
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "rep78\\s+69\\s+3\\.405797\\s+\\.9899323\\s+1\\s+5")
  expect_manual_output_match(res, "weight\\s+74\\s+3019\\.459\\s+777\\.1936\\s+1760\\s+4840")
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.4601885\\s+0\\s+1")
})
