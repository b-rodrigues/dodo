# Stata 19 Base Reference Manual — tabulateoneway
# https://www.stata.com/manuals/rtabulateoneway.pdf
#
#   use "hiway.dta"
#   summarize spdlimit
#   tabulate spdlimit

test_that("tabulateoneway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hiway.dta\"",
      "summarize spdlimit",
      "tabulate spdlimit"
    )
    , data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "spdlimit\\s+39\\s+55\\s+5\\.848977\\s+40\\s+70")
  expect_manual_output_match(res, "40\\s+1\\s+2\\.56\\s+2\\.56")
  expect_manual_output_match(res, "45\\s+3\\s+7\\.69\\s+10\\.26")
  expect_manual_output_match(res, "50\\s+7\\s+17\\.95\\s+28\\.21")
  expect_manual_output_match(res, "55\\s+15\\s+38\\.46\\s+66\\.67")
  expect_manual_output_match(res, "60\\s+11\\s+28\\.21\\s+94\\.87")
  expect_manual_output_match(res, "65\\s+1\\s+2\\.56\\s+97\\.44")
  expect_manual_output_match(res, "70\\s+1\\s+2\\.56\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+39\\s+100\\.00")
})

