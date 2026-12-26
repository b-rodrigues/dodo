# Stata 19 Base Reference Manual — poisson
# https://www.stata.com/manuals/rpoisson.pdf
#
#   use "airline.dta"
#   list
#   poisson injuries XYZowned, exposure(n) irr

test_that("poisson: manual example output", {
  res <- run_manual_example(
    c(
      "use \"airline.dta\"",
      "list",
      "poisson injuries XYZowned, exposure(n) irr"
    )
    , data = c("airline")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+9")
  expect_manual_output_match(res, "XYZowned\\s+1\\.463467\\s+\\.406872\\s+1\\.37\\s+0\\.171\\s+\\.8486578\\s+2\\.523675")
  expect_manual_output_match(res, "_cons\\s+58\\.04416\\s+8\\.558145\\s+27\\.54\\s+0\\.000\\s+43\\.47662\\s+77\\.49281")
})

test_that("poisson: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("airline")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 9L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

