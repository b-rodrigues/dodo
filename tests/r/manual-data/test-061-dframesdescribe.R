# Stata 19 Data Management Reference Manual — dframesdescribe
# https://www.stata.com/manuals/dframesdescribe.pdf
#
#   clear frames
#   use "census.dta"
#   frame rename default census
#   frame create housing
#   frame change housing
#   use "hsng.dta"
#   frames describe
#   frames describe state region pop*
#   frames describe pop*, frames(housing)
#   frames describe, frames(housing) short

test_that("dframesdescribe: manual example output", {
  res <- run_manual_example(
    c(
      "clear frames",
      "use \"census.dta\"",
      "frame rename default census",
      "frame create housing",
      "frame change housing",
      "use \"hsng.dta\"",
      "frames describe",
      "frames describe state region pop*",
      "frames describe pop*, frames(housing)",
      "frames describe, frames(housing) short"
    )
    , data = c("census", "hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframesdescribe: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

