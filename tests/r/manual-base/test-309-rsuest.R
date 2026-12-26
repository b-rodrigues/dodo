# Stata 19 Base Reference Manual — suest
# https://www.stata.com/manuals/rsuest.pdf
#
#   use "sysdsn4.dta"
#   mlogit insure age male
#   estimates title: All three insurance forms
#   estimates store m1
#   quietly mlogit insure age male if insure != "Uninsure":insure
#   estimates title: insure != "Uninsure":insure
#   estimates store m2
#   quietly mlogit insure age male if insure != "Prepaid":insure
#   estimates title: insure != "Prepaid":insure
#   estimates store m3
#   estimates dir
#   estimates table m1 m2 m3, star stats(N ll) keep(Prepaid: Uninsure:)
#   hausman m2 m1, alleqs constant
#   hausman m3 m1, alleqs constant
#   suest m1 m2, noomitted
#   test [m1_Prepaid = m2_Prepaid], cons
#   suest m1 m3, noomitted

test_that("suest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn4.dta\"",
      "mlogit insure age male",
      "estimates title: All three insurance forms",
      "estimates store m1",
      "quietly mlogit insure age male if insure != \"Uninsure\":insure",
      "estimates title: insure != \"Uninsure\":insure",
      "estimates store m2",
      "quietly mlogit insure age male if insure != \"Prepaid\":insure",
      "estimates title: insure != \"Prepaid\":insure",
      "estimates store m3",
      "estimates dir",
      "estimates table m1 m2 m3, star stats(N ll) keep(Prepaid: Uninsure:)",
      "hausman m2 m1, alleqs constant",
      "hausman m3 m1, alleqs constant",
      "suest m1 m2, noomitted",
      "test [m1_Prepaid = m2_Prepaid], cons",
      "suest m1 m3, noomitted"
    )
    , data = c("sysdsn4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "age\\s+-\\.0100251\\s+\\.0060181\\s+-1\\.67\\s+0\\.096\\s+-\\.0218204\\s+\\.0017702")
  expect_manual_output_match(res, "male\\s+\\.5095747\\s+\\.1977893\\s+2\\.58\\s+0\\.010\\s+\\.1219147\\s+\\.8972346")
  expect_manual_output_match(res, "_cons\\s+\\.2633838\\s+\\.2787575\\s+0\\.94\\s+0\\.345\\s+-\\.2829708\\s+\\.8097383")
})

test_that("suest: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn4")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 615L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

