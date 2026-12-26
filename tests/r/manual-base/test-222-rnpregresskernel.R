# Stata 19 Base Reference Manual — npregresskernel
# https://www.stata.com/manuals/rnpregresskernel.pdf
#
#   use "dui.dta"
#   npregress kernel citations fines

test_that("npregresskernel: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress kernel citations fines"
    )
    , data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Local-linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+500")
})

test_that("npregresskernel: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("dui")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 500L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

