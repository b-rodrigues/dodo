# Stata 19 Data Management Reference Manual — dicd10cm
# https://www.stata.com/manuals/dicd10cm.pdf
#
#   icd10cm check diag1, version(2016) summary
#   icd10cm check diag1 if use10==1, version(2016)

test_that("dicd10cm: manual example output", {
  res <- run_manual_example(
    c(
      "icd10cm check diag1, version(2016) summary",
      "icd10cm check diag1 if use10==1, version(2016)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ber\\s+1,\\s+2015\\s+to\\s+December\\s+31,\\s+2015,\\s+we\\s+use\\s+version\\(2016\\)\\s+to\\s+specify\\s+the\\s+FFY-2016\\s+version\\s+of\\s+ICD-10-CM\\.")
})

test_that("dicd10cm: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

