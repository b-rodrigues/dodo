# Stata 19 Base Reference Manual — nptrend
# https://www.stata.com/manuals/rnptrend.pdf
#
#   use "migraine.dta"
#   tabulate dose relief, row nokey
#   nptrend relief, group(dose) carmitage
#   nptrend relief, group(dose) carmitage exact
#   nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))

test_that("nptrend: manual example output", {
  res <- run_manual_example(
    c(
      "use \"migraine.dta\"",
      "tabulate dose relief, row nokey",
      "nptrend relief, group(dose) carmitage",
      "nptrend relief, group(dose) carmitage exact",
      "nptrend relief, group(dose) carmitage exact(montecarlo, show reps(100000) dots(1000) rseed(1234))"
    )
    , data = c("migraine")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_pm_1\\s+\\.003\\s+lower\\s+97435\\s+100000\\s+\\.9744\\s+\\.0005\\s+\\.9734\\s+\\.9753")
  expect_manual_output_match(res, "upper\\s+2959\\s+100000\\s+\\.0296\\s+\\.0005\\s+\\.0285\\s+\\.0307")
})

test_that("nptrend: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("migraine")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

