# Stata 19 Base Reference Manual — tnbreg
# https://www.stata.com/manuals/rtnbreg.pdf
#
#   use "medpar.dta"
#   tnbreg los died hmo type2-type3, vce(cluster provnum) nolog

test_that("tnbreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"medpar.dta\"",
      "tnbreg los died hmo type2-type3, vce(cluster provnum) nolog"
    )
    , data = c("medpar")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,495")
  expect_manual_output_match(res, "died\\s+-\\.2521884\\s+\\.061533\\s+-4\\.10\\s+0\\.000\\s+-\\.3727908\\s+-\\.1315859")
  expect_manual_output_match(res, "hmo\\s+-\\.0754173\\s+\\.0533132\\s+-1\\.41\\s+0\\.157\\s+-\\.1799091\\s+\\.0290746")
  expect_manual_output_match(res, "type2\\s+\\.2685095\\s+\\.0666474\\s+4\\.03\\s+0\\.000\\s+\\.137883\\s+\\.3991359")
})

test_that("tnbreg: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("medpar")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1495L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

