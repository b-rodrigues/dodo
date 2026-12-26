# Stata 19 Base Reference Manual — reg3
# https://www.stata.com/manuals/rreg3.pdf
#
#   use "klein.dta"
#   reg3 (consump wagepriv wagegovt) (wagepriv consump govt capital1)

test_that("reg3: manual example output", {
  res <- run_manual_example(
    c(
      "use \"klein.dta\"",
      "reg3 (consump wagepriv wagegovt) (wagepriv consump govt capital1)"
    )
    , data = c("klein")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "consump\\s+22\\s+2\\s+1\\.776297\\s+0\\.9388\\s+208\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "wagepriv\\s+22\\s+3\\s+2\\.372443\\s+0\\.8542\\s+80\\.04\\s+0\\.0000")
  expect_manual_output_match(res, "wagepriv\\s+\\.8012754\\s+\\.1279329\\s+6\\.26\\s+0\\.000\\s+\\.5505314\\s+1\\.052019")
  expect_manual_output_match(res, "wagegovt\\s+1\\.029531\\s+\\.3048424\\s+3\\.38\\s+0\\.001\\s+\\.432051\\s+1\\.627011")
})

test_that("reg3: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("klein")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

