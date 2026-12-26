# Stata 19 Base Reference Manual — test
# https://www.stata.com/manuals/rtest.pdf
#
#   use "census3.dta"
#   regress brate medage c.medage#c.medage i.region
#   test 3.region=0

test_that("test: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census3.dta\"",
      "regress brate medage c.medage#c.medage i.region",
      "test 3.region=0"
    )
    , data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+38803\\.4208\\s+5\\s+7760\\.68416\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+3393\\.39921\\s+44\\s+77\\.1227094\\s+R-squared\\s+=\\s+0\\.9196")
  expect_manual_output_match(res, "medage\\s+-109\\.0958\\s+13\\.52452\\s+-8\\.07\\s+0\\.000\\s+-136\\.3527\\s+-81\\.83892")
  expect_manual_output_match(res, "c\\.medage\\s+1\\.635209\\s+\\.2290536\\s+7\\.14\\s+0\\.000\\s+1\\.173582\\s+2\\.096836")
})

test_that("test: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census3")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

