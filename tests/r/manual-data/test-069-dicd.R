# Stata 19 Data Management Reference Manual — dicd
# https://www.stata.com/manuals/dicd.pdf
#
#   use "nhds2010.dta"
#   keep recid age sex dx1 dx2 dx3
#   list in 1/10, noobs
#   reshape long dx, i(recid) j(dxnum)
#   list in 1/9, sepby(recid) noobs
#   icd9 check dx, generate(prob)
#   by recid, sort: egen numprobs=total(anyprob)
#   list recid dxnum dx anyprob numprobs in 1/9, sepby(recid) noobs
#   drop prob anyprob
#   reshape wide dx, i(recid) j(dxnum)
#   list in 1/3, noobs

test_that("dicd: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhds2010.dta\"",
      "keep recid age sex dx1 dx2 dx3",
      "list in 1/10, noobs",
      "reshape long dx, i(recid) j(dxnum)",
      "list in 1/9, sepby(recid) noobs",
      "icd9 check dx, generate(prob)",
      "by recid, sort: egen numprobs=total(anyprob)",
      "list recid dxnum dx anyprob numprobs in 1/9, sepby(recid) noobs",
      "drop prob anyprob",
      "reshape wide dx, i(recid) j(dxnum)",
      "list in 1/3, noobs"
    )
    , data = c("nhds2010")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "dx\\s+->\\s+dx1\\s+dx2\\s+dx3")
})

test_that("dicd: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhds2010")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

