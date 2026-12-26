# Stata 19 Base Reference Manual — logitpostestimation
# https://www.stata.com/manuals/rlogitpostestimation.pdf
#
#   use "repair.dta"
#   logit foreign b3.repair
#   predict p
#   summarize foreign p
#   predict p2, rules
#   summarize foreign p p2
#   predict p3, asif
#   summarize foreign p p2 p3

test_that("logitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"repair.dta\"",
      "logit foreign b3.repair",
      "predict p",
      "summarize foreign p",
      "predict p2, rules",
      "summarize foreign p p2",
      "predict p3, asif",
      "summarize foreign p p2 p3"
    )
    , data = c("repair")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+58\\s+\\.2068966\\s+\\.4086186\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+48\\s+\\.25\\s+\\.1956984\\s+\\.1\\s+\\.5")
  expect_manual_output_match(res, "p2\\s+58\\s+\\.2068966\\s+\\.2016268\\s+0\\s+\\.5")
  expect_manual_output_match(res, "p3\\s+58\\s+\\.2931035\\s+\\.2016268\\s+\\.1\\s+\\.5")
})

test_that("logitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("repair")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

