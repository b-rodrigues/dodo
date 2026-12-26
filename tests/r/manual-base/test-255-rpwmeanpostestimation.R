# Stata 19 Base Reference Manual — pwmeanpostestimation
# https://www.stata.com/manuals/rpwmeanpostestimation.pdf
#
#   use "yield.dta"
#   pwmean yield, over(fertilizer)
#   testnl (_b[4.fertilizer] - _b[5.fertilizer])/_b[5.fertilizer] = 0.1

test_that("pwmeanpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "pwmean yield, over(fertilizer)",
      "testnl (_b[4.fertilizer] - _b[5.fertilizer])/_b[5.fertilizer] = 0.1"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "fertilizer\\s+18-24-06\\s+instead\\s+of\\s+fertilizer\\s+29-03-04\\s+is\\s+significantly\\s+different\\s+from\\s+10%\\.")
})

test_that("pwmeanpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

