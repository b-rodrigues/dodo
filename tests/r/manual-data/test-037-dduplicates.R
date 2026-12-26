# Stata 19 Data Management Reference Manual — dduplicates
# https://www.stata.com/manuals/dduplicates.pdf
#
#   use "dupxmpl.dta"
#   duplicates report
#   duplicates list
#   duplicates drop
#   duplicates tag, gen(tag)
#   duplicates tag, generate(newvar)

test_that("dduplicates: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dupxmpl.dta\"",
      "duplicates report",
      "duplicates list",
      "duplicates drop",
      "duplicates tag, gen(tag)",
      "duplicates tag, generate(newvar)"
    )
    , data = c("dupxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dduplicates: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("dupxmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

