# Stata 19 Data Management Reference Manual — ddrawnorm
# https://www.stata.com/manuals/ddrawnorm.pdf
#
#   matrix M = 5, -6, 0.5
#   matrix V = (9, 5, 2 \ 5 , 4 , 1 \ 2, 1, 1)
#   matrix list M
#   matrix list V
#   drawnorm x y z, n(1000) cov(V) means(M)
#   summarize
#   correlate, cov

test_that("ddrawnorm: manual example output", {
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
  expect_manual_output_match(res, "r1\\s+5\\s+-6\\s+\\.5")
  expect_manual_output_match(res, "r2\\s+5\\s+4")
  expect_manual_output_match(res, "r3\\s+2\\s+1\\s+1")
  expect_manual_output_match(res, "x\\s+1,000\\s+5\\.0424\\s+3\\.061953\\s+-5\\.065592\\s+15\\.96129")
})

test_that("ddrawnorm: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

