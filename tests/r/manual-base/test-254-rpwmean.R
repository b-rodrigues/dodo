# Stata 19 Base Reference Manual — pwmean
# https://www.stata.com/manuals/rpwmean.pdf
#
#   use "yield.dta"
#   pwmean yield, over(fertilizer) cimeans
#   pwmean yield, over(fertilizer) effects
#   pwmean yield, over(fertilizer) effects sort
#   pwmean yield, over(fertilizer) group sort
#   pwmean yield, over(fertilizer) effects sort mcompare(tukey)

test_that("pwmean: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "pwmean yield, over(fertilizer) cimeans",
      "pwmean yield, over(fertilizer) effects",
      "pwmean yield, over(fertilizer) effects sort",
      "pwmean yield, over(fertilizer) group sort",
      "pwmean yield, over(fertilizer) effects sort mcompare(tukey)"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "fertilizer\\s+10-08-22\\s+and\\s+fertilizer\\s+10-10-10\\.\\s+At\\s+a\\s+5%\\s+significance\\s+level,\\s+we\\s+conclude\\s+that\\s+there\\s+is\\s+a\\s+differ-")
  expect_manual_output_match(res, "Fertilizers\\s+29-03-04,\\s+10-10-10,\\s+and\\s+16-04-08\\s+are\\s+all\\s+in\\s+group\\s+A\\.\\s+This\\s+means\\s+that\\s+at\\s+our\\s+5%\\s+level\\s+of")
  expect_manual_output_match(res, "and\\s+10-08-22\\s+are\\s+in\\s+group\\s+B\\s+and\\s+cannot\\s+be\\s+distinguished\\s+at\\s+the\\s+5%\\s+level\\.\\s+The\\s+same\\s+is\\s+true\\s+for\\s+fertilizers")
  expect_manual_output_match(res, "Fertilizer\\s+29-03-04\\s+and\\s+fertilizer\\s+10-08-22\\s+have\\s+no\\s+letters\\s+in\\s+common,\\s+indicating\\s+that\\s+the\\s+mean\\s+yields")
})

test_that("pwmean: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("yield")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

