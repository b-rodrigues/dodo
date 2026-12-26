# Stata 19 Base Reference Manual — marginsplot
# https://www.stata.com/manuals/rmarginsplot.pdf
#
#   use "nhanes2.dta"
#   anova bpsystol agegrp##sex
#   regress bpsystol agegrp##sex
#   margins agegrp
#   marginsplot
#   margins agegrp#sex
#   marginsplot
#   margins r.sex@agegrp
#   marginsplot, yline(0)

test_that("marginsplot: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2.dta\"",
      "anova bpsystol agegrp##sex",
      "regress bpsystol agegrp##sex",
      "margins agegrp",
      "marginsplot",
      "margins agegrp#sex",
      "marginsplot",
      "margins r.sex@agegrp",
      "marginsplot, yline(0)"
    )
    , data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+10,351\\s+R-squared\\s+=\\s+0\\.2497")
  expect_manual_output_match(res, "Model\\s+1407229\\.3\\s+11\\s+127929\\.93\\s+312\\.88\\s+0\\.0000")
  expect_manual_output_match(res, "agegrp\\s+1243037\\.8\\s+5\\s+248607\\.56\\s+608\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "sex\\s+27728\\.379\\s+1\\s+27728\\.379\\s+67\\.81\\s+0\\.0000")
})

test_that("marginsplot: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10351L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

