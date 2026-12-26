# Stata 19 Base Reference Manual — ziologit
# https://www.stata.com/manuals/rziologit.pdf
#
#   use "tobacco.dta"
#   ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)
#   ziologit, or

test_that("ziologit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"tobacco.dta\"",
      "ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)",
      "ziologit, or"
    )
    , data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated\\s+ordered\\s+logit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+15,000")
  expect_manual_output_match(res, "education\\s+\\.9239328\\s+\\.0202141\\s+45\\.71\\s+0\\.000\\s+\\.8843139\\s+\\.9635516")
  expect_manual_output_match(res, "income\\s+1\\.289223\\s+\\.0285828\\s+45\\.10\\s+0\\.000\\s+1\\.233202\\s+1\\.345244")
  expect_manual_output_match(res, "age\\s+-1\\.393183\\s+\\.0352799\\s+-39\\.49\\s+0\\.000\\s+-1\\.462331\\s+-1\\.324036")
})

test_that("ziologit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("tobacco")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 15000L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

