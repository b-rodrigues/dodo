# Stata 19 Data Management Reference Manual — dreshape
# https://www.stata.com/manuals/dreshape.pdf
#
#   use "reshape1.dta"
#   list
#   reshape long inc ue, i(id) j(year)
#   list, sep(3)
#   reshape wide inc ue, i(id) j(year)
#   list

test_that("dreshape: manual example output", {
  res <- run_manual_example(
    c(
      "use \"reshape1.dta\"",
      "list",
      "reshape long inc ue, i(id) j(year)",
      "list, sep(3)",
      "reshape wide inc ue, i(id) j(year)",
      "list"
    )
    , data = c("reshape1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "inc\\s+->\\s+inc80\\s+inc81\\s+inc82")
  expect_manual_output_match(res, "ue\\s+->\\s+ue80\\s+ue81\\s+ue82")
})

test_that("dreshape: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("reshape1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

