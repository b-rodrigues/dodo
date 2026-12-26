# Stata 19 Base Reference Manual — lroc
# https://www.stata.com/manuals/rlroc.pdf
#
#   use "heart.dta"
#   logistic death i.site i.hcabg i.killip i.age
#   lroc

test_that("lroc: manual example output", {
  res <- run_manual_example(
    c(
      "use \"heart.dta\"",
      "logistic death i.site i.hcabg i.killip i.age",
      "lroc"
    )
    , data = c("heart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,483")
  expect_manual_output_match(res, "Anterior\\s+1\\.901333\\s+\\.3185757\\s+3\\.83\\s+0\\.000\\s+1\\.369103\\s+2\\.640464")
  expect_manual_output_match(res, "_cons\\s+\\.0063961\\s+\\.0016541\\s+-19\\.54\\s+0\\.000\\s+\\.0038529\\s+\\.010618")
})

test_that("lroc: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("heart")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 4483L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

