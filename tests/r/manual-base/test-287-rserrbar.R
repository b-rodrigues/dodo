# Stata 19 Base Reference Manual — serrbar
# https://www.stata.com/manuals/rserrbar.pdf
#
#   use "assembly.dta"
#   list, sep(0) divider
#   serrbar mean std date, scale(2) title("Observed weight variation") sub("San Francisco plant, 1/8 to 1/16") yline(195) yaxis(1 2) ylab(195, axis(2)) ytitle("", axis(2))

test_that("serrbar: manual example output", {
  res <- run_manual_example(
    c(
      "use \"assembly.dta\"",
      "list, sep(0) divider",
      "serrbar mean std date, scale(2) title(\"Observed weight variation\") sub(\"San Francisco plant, 1/8 to 1/16\") yline(195) yaxis(1 2) ylab(195, axis(2)) ytitle(\"\", axis(2))"
    )
    , data = c("assembly")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("serrbar: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("assembly")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

