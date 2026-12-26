# Stata 19 Base Reference Manual — pwcompare
# https://www.stata.com/manuals/rpwcompare.pdf
#
#   use "yield.dta"
#   regress yield i.fertilizer
#   pwcompare fertilizer, cimargins
#   pwcompare fertilizer
#   pwcompare fertilizer, effects sort
#   pwcompare fertilizer, groups sort

test_that("pwcompare: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "regress yield i.fertilizer",
      "pwcompare fertilizer, cimargins",
      "pwcompare fertilizer",
      "pwcompare fertilizer, effects sort",
      "pwcompare fertilizer, groups sort"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1078\\.84207\\s+4\\s+269\\.710517\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0004")
  expect_manual_output_match(res, "Residual\\s+9859\\.55334\\s+195\\s+50\\.561812\\s+R-squared\\s+=\\s+0\\.0986")
  expect_manual_output_match(res, "_cons\\s+41\\.36243\\s+1\\.124298\\s+36\\.79\\s+0\\.000\\s+39\\.14509\\s+43\\.57977")
  expect_manual_output_match(res, "fertilizers\\s+10-10-10\\s+and\\s+10-08-22\\s+are\\s+equivalent—as\\s+we\\s+would\\s+do\\s+for\\s+18-24-06\\s+vs\\s+10-10-10,\\s+29-03-")
})

test_that("pwcompare: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 200L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

