# Stata 19 Base Reference Manual — tabulatetwoway
# https://www.stata.com/manuals/rtabulatetwoway.pdf
#
#   use "hiway2.dta"
#   tabulate spdcat rate
#   tabulate spdcat rate, row
#   tabulate spdcat rate, row column cell
#   tabulate spdcat rate, row nofreq

test_that("tabulatetwoway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hiway2.dta\"",
      "tabulate spdcat rate",
      "tabulate spdcat rate, row",
      "tabulate spdcat rate, row column cell",
      "tabulate spdcat rate, row nofreq"
    )
    , data = c("hiway2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "below\\s+4,\\s+4\\s+–\\s+7,\\s+and\\s+above\\s+7\\s+per\\s+million\\s+vehicle\\s+miles\\.\\s+Let's\\s+make\\s+a\\s+table\\s+of\\s+the\\s+speed\\s+limit\\s+category\\s+and")
  expect_manual_output_match(res, "Above\\s+60\\s+2\\s+0\\s+0\\s+2")
  expect_manual_output_match(res, "Above\\s+60\\s+2\\s+0\\s+0\\s+2")
  expect_manual_output_match(res, "Above\\s+60\\s+2\\s+0\\s+0\\s+2")
})

test_that("tabulatetwoway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hiway2")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

