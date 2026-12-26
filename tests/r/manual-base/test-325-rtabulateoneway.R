# Stata 19 Base Reference Manual — tabulateoneway
# https://www.stata.com/manuals/rtabulateoneway.pdf
#
#   use "hiway.dta"
#   summarize spdlimit
#   tabulate spdlimit

test_that("tabulateoneway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hiway.dta\"",
      "summarize spdlimit",
      "tabulate spdlimit"
    )
    , data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "spdlimit\\s+39\\s+55\\s+5\\.848977\\s+40\\s+70")
})

test_that("tabulateoneway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hiway")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

