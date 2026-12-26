# Stata 19 Base Reference Manual — mlexp
# https://www.stata.com/manuals/rmlexp.pdf
#
# Example 1: The gamma density function
#   use "cpswage.dta"
#   mlexp ({a}*ln({b}) - lngamma({a}) + ({a}-1)*ln(wage) - {b}*wage)

test_that("mlexp: manual example output", {
  res <- run_manual_example(
    c(
      'use "cpswage.dta", clear',
      "mlexp ({a}*ln({b}) - lngamma({a}) + ({a}-1)*ln(wage) - {b}*wage)"
    ),
    data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
  expect_manual_output_match(res, "/a\\s+1\\.097287\\s+\\.0054134\\s+202\\.70\\s+0\\.000\\s+1\\.086677\\s+1\\.107897")
  expect_manual_output_match(res, "/b\\s+\\.2406718\\s+\\.0014917\\s+161\\.34\\s+0\\.000\\s+\\.2377482\\s+\\.2435954")
})
