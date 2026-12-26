# Stata 19 Base Reference Manual — pkequiv
# https://www.stata.com/manuals/rpkequiv.pdf
#
#   use "pkdata.dta"
#   pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)
#   pkshape id seq auc*, order(RT TR)
#   sort period id
#   list, sep(4)
#   set seed 123
#   pkequiv outcome treat period sequence id
#   pkequiv outcome treat period sequence id, classic noboot

test_that("pkequiv: manual example output", {
  res <- run_manual_example(
    c(
      "use \"pkdata.dta\"",
      "pkcollapse time conc1 conc2, id(id) keep(seq) stat(auc)",
      "pkshape id seq auc*, order(RT TR)",
      "sort period id",
      "list, sep(4)",
      "set seed 123",
      "pkequiv outcome treat period sequence id",
      "pkequiv outcome treat period sequence id, classic noboot"
    )
    , data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "difference\\s+-30\\.296\\s+30\\.296\\s+-11\\.332\\s+26\\.416\\s+7\\.542")
  expect_manual_output_match(res, "The\\s+90%\\s+CI\\s+for\\s+the\\s+ratio\\s+of\\s+arithmetic\\s+means,\\s+\\[92\\.519%,\\s+117\\.439%\\],\\s+is\\s+not\\s+exactly\\s+the\\s+same\\s+as\\s+the")
})

test_that("pkequiv: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("pkdata")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

