# Stata 19 Base Reference Manual — tetrachoric
# https://www.stata.com/manuals/rtetrachoric.pdf
#
#   use "familyvalues.dta"
#   tabulate RS075 RS076
#   correlate RS074 RS075 RS076
#   tetrachoric RS074 RS075 RS076

test_that("tetrachoric: manual example output", {
  res <- run_manual_example(
    c(
      "use \"familyvalues.dta\"",
      "tabulate RS075 RS076",
      "correlate RS074 RS075 RS076",
      "tetrachoric RS074 RS075 RS076"
    )
    , data = c("familyvalues")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "RS075\\s+0\\.0396\\s+1\\.0000")
  expect_manual_output_match(res, "RS076\\s+0\\.1595\\s+0\\.3830\\s+1\\.0000")
  expect_manual_output_match(res, "RS075\\s+0\\.0689\\s+1\\.0000")
  expect_manual_output_match(res, "RS076\\s+0\\.2480\\s+0\\.6427\\s+1\\.0000")
})

