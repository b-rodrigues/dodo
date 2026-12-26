# Stata 19 Base Reference Manual — set_defaults
# https://www.stata.com/manuals/rset_defaults.pdf
#
#   set_defaults trace

test_that("set_defaults: manual example output", {
  res <- run_manual_example(
    c(
      "set_defaults trace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "-> set trace off")
  expect_manual_output_match(res, "-> set tracedepth 32000")
  expect_manual_output_match(res, "-> set traceexpand on")
  expect_manual_output_match(res, "-> set tracesep on")
  expect_manual_output_match(res, "-> set traceindent on")
  expect_manual_output_match(res, "-> set tracenumber off")
  expect_manual_output_match(res, "-> set tracehilite")
  expect_manual_output_match(res, "\\(preferences reset\\)")
})

