# Stata 19 Base Reference Manual — suest
# https://www.stata.com/manuals/rsuest.pdf
#
#   use "sysdsn4.dta", clear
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
      'use "sysdsn4.dta", clear',
      "mlogit insure age male",
      "estimates title: All three insurance forms",
      "estimates store m1",
      'quietly mlogit insure age male if insure != "Uninsure":insure',
      'estimates title: insure != "Uninsure":insure',
      "estimates store m2",
      'quietly mlogit insure age male if insure != "Prepaid":insure',
      'estimates title: insure != "Prepaid":insure',
      "estimates store m3",
      "estimates dir",
      "estimates table m1 m2 m3, star stats(N ll) keep(Prepaid: Uninsure:)",
      "hausman m2 m1, alleqs constant",
      "hausman m3 m1, alleqs constant",
      "suest m1 m2, noomitted",
      "test [m1_Prepaid = m2_Prepaid], cons",
      "suest m1 m3, noomitted"
    ),
    data = c("sysdsn4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "m1\\s+mlogit\\s+insure\\s+9\\s+All three insurance forms")
  expect_manual_output_match(res, "N\\s+615\\s+570\\s+338")
  expect_manual_output_match(res, "ll\\s+-551\\.32802\\s+-390\\.48643\\s+-131\\.76807")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.9944")
  expect_manual_output_match(res, "=\\s*-0\\.18")
  expect_manual_output_match(res, "Simultaneous\\s+results\\s+for\\s+m1,\\s+m2\\s+Number\\s+of\\s+obs\\s*=\\s*615")
  expect_manual_output_match(res, "age\\s+-\\.0100251\\s+\\.0059403\\s+-1\\.69\\s+0\\.091")
  expect_manual_output_match(res, "male\\s+\\.5144003\\s+\\.1996133\\s+2\\.58\\s+0\\.010")
  expect_manual_output_match(res, "chi2\\(\\s*3\\)\\s*=\\s*0\\.89")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.8266")
})
