# Stata 19 Functions Reference Manual - ustrregexrf(s1,re,s2,noc)
test_that("fn ustrregexrf: replace first Unicode regex match", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrregexrf(\"très près\", \"rès\", \"X\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, sub("rès", "X", "très près", fixed = TRUE))
})

