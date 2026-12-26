# Stata 19 Data Management Reference Manual — dexpandcl
# https://www.stata.com/manuals/dexpandcl.pdf
#
#   use "expclxmpl.dta"
#   list, sepby(cl)
#   expandcl n, generate(newcl) cluster(cl)
#   sort newcl cl x
#   list, sepby(newcl)

test_that("dexpandcl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"expclxmpl.dta\"",
      "list, sepby(cl)",
      "expandcl n, generate(newcl) cluster(cl)",
      "sort newcl cl x",
      "list, sepby(newcl)"
    )
    , data = c("expclxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dexpandcl: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("expclxmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

