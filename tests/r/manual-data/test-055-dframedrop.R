# Stata 19 Data Management Reference Manual — frame drop
# https://www.stata.com/manuals/dframedrop.pdf
#
# Example 1:
#   frame drop cars
# Example 2:
#   frame drop auto*
# Example 3:
#   frame drop f???

test_that("dframedrop: manual example 1 drops a named frame", {
  res <- run_manual_example(c(
    "frame create cars",
    "frame drop cars",
    "frames dir"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "^\\s*(\\*\\s*)?cars\\s")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?default\\s")
})

test_that("dframedrop: manual example 2 drops frames matching auto*", {
  res <- run_manual_example(c(
    "frame create auto1",
    "frame create auto2",
    "frame create keepme",
    "frame drop auto*",
    "frames dir"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "^\\s*(\\*\\s*)?auto[12]\\s")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?keepme\\s")
})

test_that("dframedrop: manual example 3 drops f followed by exactly three characters", {
  res <- run_manual_example(c(
    "frame create f12",
    "frame create f123",
    "frame create f1234",
    "frame drop f???",
    "frames dir"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "^\\s*(\\*\\s*)?f123\\s")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?f12\\s")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?f1234\\s")
})
