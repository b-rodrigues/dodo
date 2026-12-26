# Stata 19 Base Reference Manual — pksumm
# https://www.stata.com/manuals/rpksumm.pdf
#
#   use "pksumm.dta"
#   list, sep(0)
#   pksumm id time conc
#   pksumm id time conc, graph bins(20)
#   pksumm id time conc, stat(auclog) graph bins(20)

test_that("pksumm: manual example output", {
  res <- run_manual_example(
    c(
      "use \"pksumm.dta\"",
      "list, sep(0)",
      "pksumm id time conc",
      "pksumm id time conc, graph bins(20)",
      "pksumm id time conc, stat(auclog) graph bins(20)"
    )
    , data = c("pksumm")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "auc\\s+150\\.74\\s+150\\.96\\s+123\\.07\\s+-0\\.26\\s+2\\.10\\s+0\\.69")
  expect_manual_output_match(res, "aucline\\s+408\\.30\\s+214\\.17\\s+188856\\.87\\s+2\\.57\\s+8\\.93\\s+0\\.00")
  expect_manual_output_match(res, "aucexp\\s+691\\.68\\s+297\\.08\\s+762679\\.94\\s+2\\.56\\s+8\\.87\\s+0\\.00")
  expect_manual_output_match(res, "auclog\\s+688\\.98\\s+297\\.67\\s+797237\\.24\\s+2\\.59\\s+9\\.02\\s+0\\.00")
})

test_that("pksumm: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("pksumm")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

