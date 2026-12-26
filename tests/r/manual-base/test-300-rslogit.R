# Stata 19 Base Reference Manual — slogit
# https://www.stata.com/manuals/rslogit.pdf
#
#   use "auto2yr.dta"
#   tabulate repair
#   slogit repair foreign mpg price gratio
#   test [phi1_2]_cons = [phi1_1]_cons
#   constraint define 1 [phi1_2]_cons = [phi1_1]_cons
#   slogit repair foreign mpg price gratio, constraint(1) nolog

test_that("slogit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto2yr.dta\"",
      "tabulate repair",
      "slogit repair foreign mpg price gratio",
      "test [phi1_2]_cons = [phi1_1]_cons",
      "constraint define 1 [phi1_2]_cons = [phi1_1]_cons",
      "slogit repair foreign mpg price gratio, constraint(1) nolog"
    )
    , data = c("auto2yr")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poor\\s+5\\s+3\\.70\\s+3\\.70")
  expect_manual_output_match(res, "Fair\\s+19\\s+14\\.07\\s+17\\.78")
  expect_manual_output_match(res, "Average\\s+57\\s+42\\.22\\s+60\\.00")
  expect_manual_output_match(res, "Good\\s+38\\s+28\\.15\\s+88\\.15")
})

test_that("slogit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto2yr")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 135L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

