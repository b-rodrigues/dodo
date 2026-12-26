# Stata 19 Base Reference Manual — nbregpostestimation
# https://www.stata.com/manuals/rnbregpostestimation.pdf
#
#   use "rod93.dta"
#   nbreg deaths i.cohort, nolog
#   predict count
#   predict p, pr(0, deaths)
#   summarize deaths count p

test_that("nbregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"rod93.dta\"",
      "nbreg deaths i.cohort, nolog",
      "predict count",
      "predict p, pr(0, deaths)",
      "summarize deaths count p"
    )
    , data = c("rod93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+21")
  expect_manual_output_match(res, "_cons\\s+4\\.435906\\s+\\.2107213\\s+21\\.05\\s+0\\.000\\s+4\\.0229\\s+4\\.848912")
  expect_manual_output_match(res, "alpha\\s+\\.29898\\s+\\.0929416\\s+\\.1625683\\s+\\.5498555")
  expect_manual_output_match(res, "deaths\\s+21\\s+84\\.66667\\s+48\\.84192\\s+10\\s+197")
})

test_that("nbregpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("rod93")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 21L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

