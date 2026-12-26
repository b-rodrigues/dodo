# Stata 19 Base Reference Manual — zioprobit
# https://www.stata.com/manuals/rzioprobit.pdf
#
#   use "tobacco.dta"
#   zioprobit tobacco education income i.female age, inflate(education income i.parent age i.female i.religion)
#   margins, predict(pnpar) dydx(parent)

test_that("zioprobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"tobacco.dta\"",
      "zioprobit tobacco education income i.female age, inflate(education income i.parent age i.female i.religion)",
      "margins, predict(pnpar) dydx(parent)"
    )
    , data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated\\s+ordered\\s+probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+15,000")
  expect_manual_output_match(res, "education\\s+\\.5112664\\s+\\.0102407\\s+49\\.92\\s+0\\.000\\s+\\.491195\\s+\\.5313378")
  expect_manual_output_match(res, "income\\s+\\.712975\\s+\\.0144803\\s+49\\.24\\s+0\\.000\\s+\\.6845942\\s+\\.7413559")
  expect_manual_output_match(res, "Female\\s+-\\.3975341\\s+\\.0416675\\s+-9\\.54\\s+0\\.000\\s+-\\.4792009\\s+-\\.3158674")
})

test_that("zioprobit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("tobacco")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 15000L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

