# Stata 19 Base Reference Manual — ologit
# https://www.stata.com/manuals/rologit.pdf
#
#   use "fullauto.dta"
#   tabulate rep77 foreign, chi2
#   ologit rep77 foreign

test_that("ologit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "tabulate rep77 foreign, chi2",
      "ologit rep77 foreign"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poor\\s+2\\s+1\\s+3")
  expect_manual_output_match(res, "Fair\\s+10\\s+1\\s+11")
  expect_manual_output_match(res, "Average\\s+20\\s+7\\s+27")
  expect_manual_output_match(res, "Good\\s+13\\s+7\\s+20")
})

test_that("ologit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fullauto")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 66L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

