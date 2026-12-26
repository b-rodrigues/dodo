# Stata 19 Base Reference Manual — npregressseries
# https://www.stata.com/manuals/rnpregressseries.pdf
#
#   use "dui.dta"
#   npregress series citations fines
#   describe *_*, fullnames
#   npregress series citations fines, basis(basis)
#   describe basis*, fullnames
#   npregress series citations fines, rescale(rescaled)
#   describe rescaled*, fullnames

test_that("npregressseries: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress series citations fines",
      "describe *_*, fullnames",
      "npregress series citations fines, basis(basis)",
      "describe basis*, fullnames",
      "npregress series citations fines, rescale(rescaled)",
      "describe rescaled*, fullnames"
    )
    , data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic\\s+B-spline\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+500")
  expect_manual_output_match(res, "fines\\s+-8\\.020769\\s+\\.464836\\s+-17\\.26\\s+0\\.000\\s+-8\\.931831\\s+-7\\.109707")
})

test_that("npregressseries: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("dui")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 500L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

