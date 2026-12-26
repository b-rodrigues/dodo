# Stata 19 Base Reference Manual — zip
# https://www.stata.com/manuals/rzip.pdf
#
#   use "fish.dta"
#   zip count persons livebait, inflate(child camper)

test_that("zip: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fish.dta\"",
      "zip count persons livebait, inflate(child camper)"
    )
    , data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated\\s+Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+250")
  expect_manual_output_match(res, "persons\\s+\\.8068853\\s+\\.0453288\\s+17\\.80\\s+0\\.000\\s+\\.7180424\\s+\\.8957281")
  expect_manual_output_match(res, "livebait\\s+1\\.757289\\s+\\.2446082\\s+7\\.18\\s+0\\.000\\s+1\\.277866\\s+2\\.236713")
  expect_manual_output_match(res, "_cons\\s+-2\\.178472\\s+\\.2860289\\s+-7\\.62\\s+0\\.000\\s+-2\\.739078\\s+-1\\.617865")
})

test_that("zip: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fish")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 250L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

