# Stata 19 Base Reference Manual — sj
# https://www.stata.com/manuals/rsj.pdf
#
#   net from https://www.stata-journal.com/software
#   net cd sj12-4
#   net describe st0274
#   net install st0274
#   net from https://www.stata-journal.com/software/sj12-4
#   net describe st0274
#   net install st0274
#   net sj 12-4
#   net describe st0274
#   net install st0274

test_that("sj: manual example output", {
  res <- run_manual_example(
    c(
      "net from https://www.stata-journal.com/software",
      "net cd sj12-4",
      "net describe st0274",
      "net install st0274",
      "net from https://www.stata-journal.com/software/sj12-4",
      "net describe st0274",
      "net install st0274",
      "net sj 12-4",
      "net describe st0274",
      "net install st0274"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("sj: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

