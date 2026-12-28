# Stata 19 Functions Reference Manual - abbrev(s,n)
test_that("fn abbrev: abbreviates a string", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + abbrev(\"abcdefgh\", 5) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Stata's abbrev() preserves the final character and places `~` before it.
  expect_fn_string(res, "abc~h")
})

