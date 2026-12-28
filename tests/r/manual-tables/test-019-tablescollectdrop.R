# Stata 19 Customizable Tables and Collected Results Reference Manual — collect drop
# https://www.stata.com/manuals/tablescollectdrop.pdf
#
# Quick start:
#   collect drop c1
#   collect drop c1 c2
#   collect drop _all
#   collect keep c2
# When drop or keep drops the current collection, a new collection named default
# becomes current. Stored results: s(current), s(collections).

test_that("collectdrop: drop removes the named collection", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create c2",
      "collect drop c1",
      "collect create c1",
      "collect create c3",
      "collect drop c1 c2",
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "c1")
  expect_manual_output_no_match(res, "c2")
  expect_manual_output_match(res, "c3")
})

test_that("collectdrop: keep keeps only the named collection and restores default as current", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create c2",
      "collect create c3",
      "collect keep c2",
      'display "CUR=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "default")
  expect_manual_output_match(res, "c2")
  expect_manual_output_no_match(res, "\\bc1\\b")
  expect_manual_output_no_match(res, "\\bc3\\b")
})

test_that("collectdrop: drop _all posts dropped collections to s(collections)", {
  res <- run_manual_example(
    c(
      "collect create c1",
      "collect create c2",
      "collect drop _all",
      'display "DROPPED=" s(collections)',
      'display "CUR=" s(current)',
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(grepl("c1", manual_tag(res, "DROPPED")))
  expect_true(grepl("c2", manual_tag(res, "DROPPED")))
  expect_equal(manual_tag(res, "CUR"), "default")
  cur_idx <- grep("^CUR=", res$lines)
  dir_lines <- if (length(cur_idx) > 0L) res$lines[seq(tail(cur_idx, 1L) + 1L, length(res$lines))] else res$lines
  expect_false(any(grepl("\\bc1\\b", dir_lines, perl = TRUE)))
  expect_false(any(grepl("\\bc2\\b", dir_lines, perl = TRUE)))
})
