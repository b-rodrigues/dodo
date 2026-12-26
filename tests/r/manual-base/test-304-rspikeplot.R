# Stata 19 Base Reference Manual — spikeplot
# https://www.stata.com/manuals/rspikeplot.pdf
#
#   use "ghanaage.dta"
#   spikeplot age [fw=pop], ytitle("Population in 1,000s") xlab(0(10)90) xmtick(5(10)85)

test_that("spikeplot: manual example output", {
  res <- run_manual_example(
    c(
      "use \"ghanaage.dta\"",
      "spikeplot age [fw=pop], ytitle(\"Population in 1,000s\") xlab(0(10)90) xmtick(5(10)85)"
    )
    , data = c("ghanaage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("spikeplot: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ghanaage")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

