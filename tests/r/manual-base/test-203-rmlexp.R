# Stata 19 Base Reference Manual — mlexp
# https://www.stata.com/manuals/rmlexp.pdf
#
#   use "cpswage.dta"

test_that("mlexp: manual example output", {
  res <- run_manual_example(
    c(
      "use \"cpswage.dta\""
    )
    , data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
})

test_that("mlexp: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("cpswage")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 64748L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

