# Stata 19 Base Reference Manual — nlsurpostestimation
# https://www.stata.com/manuals/rnlsurpostestimation.pdf
#
#   use "mfgcost.dta"
#   summarize s_k
#   scalar kmean = r(mean)
#   nlcom (([dkk]_cons + kmean*(kmean-1)) / kmean)

test_that("nlsurpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"mfgcost.dta\"",
      "summarize s_k",
      "scalar kmean = r(mean)",
      "nlcom (([dkk]_cons + kmean*(kmean-1)) / kmean)"
    )
    , data = c("mfgcost")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "s_k\\s+25\\s+\\.053488\\s+\\.0044795\\s+\\.04602\\s+\\.06185")
  expect_manual_output_match(res, "_nl_1\\s+-\\.3952986\\s+\\.1083535\\s+-3\\.65\\s+0\\.000\\s+-\\.6076676\\s+-\\.1829295")
})

test_that("nlsurpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("mfgcost")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

