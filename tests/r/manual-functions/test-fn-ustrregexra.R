# Stata 19 Functions Reference Manual - ustrregexra(s1,re,s2,noc)
test_that("fn ustrregexra: replace all Unicode regex matches", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrregexra(\"très près\", \"rès\", \"X\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, gsub("rès", "X", "très près", fixed = TRUE))
})

