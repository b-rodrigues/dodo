# Stata 19 Data Management Reference Manual — duplicates
# https://www.stata.com/manuals/dduplicates.pdf
#
# Example 1:
#   use "dupxmpl.dta"
#   duplicates report
#   duplicates list
#   duplicates drop
#   duplicates tag, gen(tag)
#   duplicates tag, generate(newvar)
#   browse if newvar > 0

test_that("dduplicates: manual example 1 reports, lists, and drops duplicates", {
  res <- run_manual_example(
    c(
      "use \"dupxmpl.dta\"",
      "duplicates report",
      "duplicates list",
      "duplicates drop"
    ),
    data = c("dupxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Duplicates in terms of all variables")
  expect_manual_output_match(res, "1\\s+198\\s+0")
  expect_manual_output_match(res, "2\\s+4\\s+2")
  expect_manual_output_match(res, "1\\s+42\\s+42\\s+0\\s+2")
  expect_manual_output_match(res, "1\\s+43\\s+42\\s+0\\s+2")
  expect_manual_output_match(res, "2\\s+145\\s+144\\s+4\\s+4")
  expect_manual_output_match(res, "2\\s+146\\s+144\\s+4\\s+4")
  expect_manual_output_match(res, "\\(2 observations deleted\\)")
})

test_that("dduplicates: manual example 1 tags duplicate observations", {
  res <- run_manual_example(
    c(
      "use \"dupxmpl.dta\"",
      "duplicates tag, gen(tag)",
      "tabulate tag",
      "duplicates tag, generate(newvar)",
      "browse if newvar > 0"
    ),
    data = c("dupxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Duplicates in terms of all variables")
  expect_manual_output_match(res, "0\\s+198")
  expect_manual_output_match(res, "1\\s+4")
})

test_that("dduplicates: R oracle reproduces the dupxmpl duplicate groups", {
  d <- manual_read_df("dupxmpl")
  expect_equal(nrow(d), 202L)
  key <- apply(d, 1, function(r) paste(r, collapse = "\r"))
  counts <- table(key)
  expect_equal(sort(as.integer(counts)), c(rep(1L, 198), 2L, 2L))
  expect_equal(sum(duplicated(d)), 2L)
  dup_rows <- d[duplicated(d) | duplicated(d, fromLast = TRUE), ]
  expect_equal(sort(unique(dup_rows$id)), c(42, 144))
  expect_equal(nrow(dup_rows), 4L)
})
