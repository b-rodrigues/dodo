# Stata 19 Base Reference Manual — oprobitpostestimation
# https://www.stata.com/manuals/roprobitpostestimation.pdf
#
#   use "fullauto.dta"
#   oprobit rep77 foreign length mpg
#   predict poor fair avg good exc

test_that("oprobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "oprobit rep77 foreign length mpg",
      "predict poor fair avg good exc"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("oprobitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fullauto")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

