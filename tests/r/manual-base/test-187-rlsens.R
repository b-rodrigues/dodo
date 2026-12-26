# Stata 19 Base Reference Manual — lsens
# https://www.stata.com/manuals/rlsens.pdf
#
#   use "lbw.dta"
#   logistic low age i.race smoke ui
#   lsens
#   lsens, genprob(p) gensens(sens) genspec(spec) nograph

test_that("lsens: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "logistic low age i.race smoke ui",
      "lsens",
      "lsens, genprob(p) gensens(sens) genspec(spec) nograph"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("lsens: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

