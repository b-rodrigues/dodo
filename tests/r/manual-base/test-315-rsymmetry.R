# Stata 19 Base Reference Manual — symmetry
# https://www.stata.com/manuals/rsymmetry.pdf
#
#   use "iran.dta"
#   describe
#   list in 1/5
#   symmetry before after
#   symmetry before after, contrib exact mh notable

test_that("symmetry: manual example output", {
  res <- run_manual_example(
    c(
      "use \"iran.dta\"",
      "describe",
      "list in 1/5",
      "symmetry before after",
      "symmetry before after, contrib exact mh notable"
    )
    , data = c("iran")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Agree\\s+47\\s+56\\s+38\\s+141")
  expect_manual_output_match(res, "Disagree\\s+28\\s+61\\s+31\\s+120")
  expect_manual_output_match(res, "Unsure\\s+26\\s+47\\s+10\\s+83")
})

test_that("symmetry: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("iran")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 344L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

