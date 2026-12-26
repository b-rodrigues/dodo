# Stata 19 Data Management Reference Manual — degen
# https://www.stata.com/manuals/degen.pdf
#
#   use "egenxmpl.dta"
#   egen avg = mean(chol)
#   generate deviation = chol - avg

test_that("degen: manual example output", {
  res <- run_manual_example(
    c(
      "use \"egenxmpl.dta\"",
      "egen avg = mean(chol)",
      "generate deviation = chol - avg"
    )
    , data = c("egenxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("degen: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("egenxmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

