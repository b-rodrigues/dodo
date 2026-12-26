# Stata 19 Base Reference Manual — pwcomparepostestimation
# https://www.stata.com/manuals/rpwcomparepostestimation.pdf
#
#   use "yield.dta"
#   regress yield i.fertilizer
#   pwcompare fertilizer, cimargins post
#   nlcom (pct_chg: 100*(_b[2.fertilizer] - _b[1.fertilizer])/_b[1.fertilizer])

test_that("pwcomparepostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "regress yield i.fertilizer",
      "pwcompare fertilizer, cimargins post",
      "nlcom (pct_chg: 100*(_b[2.fertilizer] - _b[1.fertilizer])/_b[1.fertilizer])"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "pct_chg\\s+8\\.758479\\s+4\\.015932\\s+2\\.18\\s+0\\.029\\s+\\.8873982\\s+16\\.62956")
})

test_that("pwcomparepostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

