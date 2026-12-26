# Stata 19 Data Management Reference Manual — ddatetimedurations
# https://www.stata.com/manuals/ddatetimedurations.pdf
#
#   use "ages.dta"
#   describe
#   list, abbreviate(12)
#   generate dob = date(str_dob, "DMY")
#   generate end_date = date(str_end_date, "DMY")
#   format dob end_date %td
#   list str_dob dob str_end_date end_date, abbreviate(12)
#   generate age = age(dob, end_date)
#   generate double fage = age_frac(dob, end_date)
#   format fage %12.0g
#   list dob end_date age fage

test_that("ddatetimedurations: manual example output", {
  res <- run_manual_example(
    c(
      "use \"ages.dta\"",
      "describe",
      "list, abbreviate(12)",
      "generate dob = date(str_dob, \"DMY\")",
      "generate end_date = date(str_end_date, \"DMY\")",
      "format dob end_date %td",
      "list str_dob dob str_end_date end_date, abbreviate(12)",
      "generate age = age(dob, end_date)",
      "generate double fage = age_frac(dob, end_date)",
      "format fage %12.0g",
      "list dob end_date age fage"
    )
    , data = c("ages")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "between\\s+28aug2019\\s+and\\s+28aug2020\\s+because\\s+2020\\s+is\\s+a\\s+leap\\s+year\\.\\s+So\\s+the\\s+fractional\\s+part\\s+for\\s+29aug2019\\s+is")
})

test_that("ddatetimedurations: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ages")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 5L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

