# Stata 19 Base Reference Manual — ziologitpostestimation
# https://www.stata.com/manuals/rziologitpostestimation.pdf
#
#   use "tobacco.dta"
#   ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)
#   margins, predict(pns) dydx(female) at(education = 17 parent = 1)

test_that("ziologitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"tobacco.dta\"",
      "ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)",
      "margins, predict(pns) dydx(female) at(education = 17 parent = 1)"
    )
    , data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+15,000")
  expect_manual_output_match(res, "Female\\s+\\.085421\\s+\\.010096\\s+8\\.46\\s+0\\.000\\s+\\.0656333\\s+\\.1052087")
})

test_that("ziologitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("tobacco")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 15000L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

