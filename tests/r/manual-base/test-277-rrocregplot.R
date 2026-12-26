# Stata 19 Base Reference Manual — rocregplot
# https://www.stata.com/manuals/rrocregplot.pdf
#
#   use "nnhs.dta"
#   rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1, replace)
#   rocregplot, at1(currage=30) at2(currage=40) at3(currage=50)

test_that("rocregplot: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nnhs.dta\"",
      "rocreg d y1, probit ctrlcov(currage male) ctrlmodel(linear) roccov(currage) cluster(id) bseed(56930) bsave(nnhs2y1, replace)",
      "rocregplot, at1(currage=30) at2(currage=40) at3(currage=50)"
    )
    , data = c("nnhs")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "DPOAE\\s+65\\s+at\\s+2kHz\\s+At\\s+1")
})

test_that("rocregplot: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nnhs")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

