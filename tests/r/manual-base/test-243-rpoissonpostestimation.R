# Stata 19 Base Reference Manual — poissonpostestimation
# https://www.stata.com/manuals/rpoissonpostestimation.pdf
#
#   use "dollhill3.dta"
#   poisson deaths smokes i.agecat, exp(pyears) irr
#   estat gof
#   ir deaths smokes pyears, by(agecat) nohet
#   constraint 1 smokes#3.agecat = smokes#4.agecat
#   poisson deaths c.smokes#agecat i.agecat, exposure(pyears) irr constraints(1)
#   estat gof
#   test smokes#1.agecat = smokes#2.agecat
#   test smokes#2.agecat = smokes#3.agecat, accum
#   constraint 2 smokes#1.agecat = smokes#2.agecat
#   poisson deaths c.smokes#agecat i.agecat, exposure(pyears) irr constraints(1/2)
#   predict p, pr(0, deaths)
#   list deaths p

test_that("poissonpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dollhill3.dta\"",
      "poisson deaths smokes i.agecat, exp(pyears) irr",
      "estat gof",
      "ir deaths smokes pyears, by(agecat) nohet",
      "constraint 1 smokes#3.agecat = smokes#4.agecat",
      "poisson deaths c.smokes#agecat i.agecat, exposure(pyears) irr constraints(1)",
      "estat gof",
      "test smokes#1.agecat = smokes#2.agecat",
      "test smokes#2.agecat = smokes#3.agecat, accum",
      "constraint 2 smokes#1.agecat = smokes#2.agecat",
      "poisson deaths c.smokes#agecat i.agecat, exposure(pyears) irr constraints(1/2)",
      "predict p, pr(0, deaths)",
      "list deaths p"
    )
    , data = c("dollhill3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Crude\\s+1\\.719823\\s+1\\.391992\\s+2\\.14353\\s+\\(exact\\)")
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
  expect_manual_output_match(res, "_cons\\s+\\.0001064\\s+\\.0000753\\s+-12\\.94\\s+0\\.000\\s+\\.0000266\\s+\\.0004256")
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
})

test_that("poissonpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("dollhill3")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

