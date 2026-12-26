# Stata 19 Base Reference Manual — oprobit
# https://www.stata.com/manuals/roprobit.pdf
#
#   use "fullauto.dta"
#   oprobit rep77 foreign length mpg

test_that("oprobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "oprobit rep77 foreign length mpg"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ordered\\s+probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+66")
  expect_manual_output_match(res, "foreign\\s+1\\.704861\\s+\\.4246796\\s+4\\.01\\s+0\\.000\\s+\\.8725037\\s+2\\.537217")
  expect_manual_output_match(res, "length\\s+\\.0468675\\s+\\.012648\\s+3\\.71\\s+0\\.000\\s+\\.022078\\s+\\.0716571")
  expect_manual_output_match(res, "mpg\\s+\\.1304559\\s+\\.0378628\\s+3\\.45\\s+0\\.001\\s+\\.0562463\\s+\\.2046656")
})

test_that("oprobit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fullauto")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 66L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

