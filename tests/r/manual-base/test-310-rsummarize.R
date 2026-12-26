# Stata 19 Base Reference Manual — summarize
# https://www.stata.com/manuals/rsummarize.pdf
#
#   use "auto2.dta"
#   summarize mpg
#   summarize, separator(4)

test_that("summarize: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "summarize mpg",
      "summarize, separator(4)"
    )
    , data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+5\\.785503\\s+12\\s+41")
  expect_manual_output_match(res, "is\\s+5\\.79\\.\\s+The\\s+minimum\\s+is\\s+12,\\s+and\\s+the\\s+maximum\\s+is\\s+41\\.")
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "rep78\\s+69\\s+3\\.405797\\s+\\.9899323\\s+1\\s+5")
})

