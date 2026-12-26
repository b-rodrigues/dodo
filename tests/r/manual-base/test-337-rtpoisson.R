# Stata 19 Base Reference Manual — tpoisson
# https://www.stata.com/manuals/rtpoisson.pdf
#
#   use "runshoes.dta"
#   tpoisson shoes rpweek mpweek male age married

test_that("tpoisson: manual example output", {
  res <- run_manual_example(
    c(
      "use \"runshoes.dta\"",
      "tpoisson shoes rpweek mpweek male age married"
    )
    , data = c("runshoes")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+60")
  expect_manual_output_match(res, "rpweek\\s+\\.1575811\\s+\\.1097893\\s+1\\.44\\s+0\\.151\\s+-\\.057602\\s+\\.3727641")
  expect_manual_output_match(res, "mpweek\\s+\\.0210673\\s+\\.0091113\\s+2\\.31\\s+0\\.021\\s+\\.0032094\\s+\\.0389252")
  expect_manual_output_match(res, "male\\s+\\.0446134\\s+\\.2444626\\s+0\\.18\\s+0\\.855\\s+-\\.4345246\\s+\\.5237513")
})

test_that("tpoisson: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("runshoes")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 60L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

