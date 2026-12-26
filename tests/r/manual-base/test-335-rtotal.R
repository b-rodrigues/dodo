# Stata 19 Base Reference Manual — total
# https://www.stata.com/manuals/rtotal.pdf
#
#   use "total.dta"
#   total heartatk [pw=swgt], over(sex)

test_that("total: manual example output", {
  res <- run_manual_example(
    c(
      "use \"total.dta\"",
      "total heartatk [pw=swgt], over(sex)"
    )
    , data = c("total")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Male\\s+944559\\s+104372\\.3\\s+739943\\s+1149175")
  expect_manual_output_match(res, "Female\\s+581590\\s+82855\\.59\\s+419156\\.3\\s+744023\\.7")
})

test_that("total: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("total")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 4946L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

