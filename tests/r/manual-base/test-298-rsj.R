# Stata 19 Base Reference Manual — sj
# https://www.stata.com/manuals/rsj.pdf
#
# All command examples in [R] sj require live internet access to
# https://www.stata-journal.com/software and package installers (`net install`)
# are intentionally omitted per repository safety rules.
#
# Manual command forms (p. 2):
#   Form 1 (long):
#     net from https://www.stata-journal.com/software
#     net cd sj12-4
#     net describe st0274
#     (net install st0274 — omitted per repository rules)
#
#   Form 2 (short):
#     net from https://www.stata-journal.com/software/sj12-4
#     net describe st0274
#     (net install st0274 — omitted per repository rules)
#
#   Form 3 (`net sj` shorthand):
#     net sj 12-4
#     net describe st0274
#     (net install st0274 — omitted per repository rules)

test_that("sj: manual long-form Stata Journal package query", {
  skip("requires live network access to stata-journal.com (net query not run offline)")
  res <- run_manual_example(
    c(
      "net from https://www.stata-journal.com/software",
      "net cd sj12-4",
      "net describe st0274"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "st0274")
  expect_manual_output_match(res, "package st0274|TITLE|DESCRIPTION")
})

test_that("sj: manual short-form Stata Journal package query", {
  skip("requires live network access to stata-journal.com (net query not run offline)")
  res <- run_manual_example(
    c(
      "net from https://www.stata-journal.com/software/sj12-4",
      "net describe st0274"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "st0274")
  expect_manual_output_match(res, "package st0274|TITLE|DESCRIPTION")
})

test_that("sj: manual net sj shorthand package query", {
  skip("requires live network access to stata-journal.com (net query not run offline)")
  res <- run_manual_example(
    c(
      "net sj 12-4",
      "net describe st0274"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "st0274")
  expect_manual_output_match(res, "package st0274|TITLE|DESCRIPTION")
})
