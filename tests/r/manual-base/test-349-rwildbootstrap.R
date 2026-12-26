# Stata 19 Base Reference Manual — wildbootstrap
# https://www.stata.com/manuals/rwildbootstrap.pdf
#
#   use "wagework.dta"
#   wildbootstrap regress wage tenure, cluster(personid) rseed(12345)
#   wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)
#   regress

test_that("wildbootstrap: manual example output", {
  res <- run_manual_example(
    c(
      "use \"wagework.dta\"",
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345)",
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)",
      "regress"
    )
    , data = c("wagework")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Performing\\s+1,000\\s+replications\\s+for\\s+p-value\\s+for\\s+tenure\\s+=\\s+0\\s+\\.\\.\\.")
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
})

test_that("wildbootstrap: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("wagework")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1928L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

