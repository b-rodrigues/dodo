# Stata 19 Base Reference Manual — mprobit
# https://www.stata.com/manuals/rmprobit.pdf
#
#   use "sysdsn1.dta"
#   mprobit insure age male nonwhite i.site

test_that("mprobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn1.dta\"",
      "mprobit insure age male nonwhite i.site"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial\\s+probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "age\\s+-\\.0098536\\s+\\.0052688\\s+-1\\.87\\s+0\\.061\\s+-\\.0201802\\s+\\.000473")
  expect_manual_output_match(res, "male\\s+\\.4774678\\s+\\.1718316\\s+2\\.78\\s+0\\.005\\s+\\.1406841\\s+\\.8142515")
  expect_manual_output_match(res, "nonwhite\\s+\\.8245003\\s+\\.1977582\\s+4\\.17\\s+0\\.000\\s+\\.4369013\\s+1\\.212099")
})

test_that("mprobit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 615L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

