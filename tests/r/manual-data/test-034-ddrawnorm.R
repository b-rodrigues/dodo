# Stata 19 Data Management Reference Manual — drawnorm
# https://www.stata.com/manuals/ddrawnorm.pdf
#
# Example 1:
#   matrix M = 5, -6, 0.5
#   matrix V = (9, 5, 2 \ 5 , 4 , 1 \ 2, 1, 1)
#   matrix list M
#   matrix list V
#   drawnorm x y z, n(1000) cov(V) means(M)
#   summarize
#   correlate, cov

test_that("ddrawnorm: manual example 1 draws from the specified multivariate normal", {
  res <- run_manual_example(
    c(
      "matrix M = 5, -6, 0.5",
      "matrix V = (9, 5, 2 \\ 5 , 4 , 1 \\ 2, 1, 1)",
      "matrix list M",
      "matrix list V",
      "drawnorm x y z, n(1000) cov(V) means(M)",
      "summarize",
      "correlate, cov"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "M\\[1,3\\]")
  expect_manual_output_match(res, "r1\\s+5\\s+-6\\s+\\.5")
  expect_manual_output_match(res, "symmetric V\\[3,3\\]")
  expect_manual_output_match(res, "r2\\s+5\\s+4")
  expect_manual_output_match(res, "r3\\s+2\\s+1\\s+1")
  expect_manual_output_match(res, "\\(obs 1,000\\)")
  expect_manual_output_match(res, "^\\s*x\\s+1,000\\s+")
  expect_manual_output_match(res, "^\\s*y\\s+1,000\\s+")
  expect_manual_output_match(res, "^\\s*z\\s+1,000\\s+")
  expect_manual_output_match(res, "\\(obs=1,000\\)")
})

test_that("ddrawnorm: R oracle checks the simulated moments are near M and V", {
  # Re-run the manual example and parse the summarize/correlate output.
  res <- run_manual_example(
    c(
      "matrix M = 5, -6, 0.5",
      "matrix V = (9, 5, 2 \\ 5 , 4 , 1 \\ 2, 1, 1)",
      "drawnorm x y z, n(1000) cov(V) means(M)",
      "summarize",
      "correlate, cov"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  rows <- grep("^\\s*[xyz]\\s+1,000\\s+", res$lines, value = TRUE)
  expect_length(rows, 3L)
  nums <- lapply(strsplit(trimws(rows), "\\s+"), function(z) {
    as.numeric(gsub(",", "", z[-1]))
  })
  means <- vapply(nums, `[[`, numeric(1), 2L)
  expect_equal(unname(means), c(5, -6, 0.5), tolerance = 0.5)
  sds <- vapply(nums, `[[`, numeric(1), 3L)
  expect_equal(unname(sds), c(3, 2, 1), tolerance = 0.5)
})
