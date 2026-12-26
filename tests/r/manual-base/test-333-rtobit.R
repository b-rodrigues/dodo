# Stata 19 Base Reference Manual — tobit
# https://www.stata.com/manuals/rtobit.pdf
#
#   use "gpa.dta"
#   tobit gpa2 hsgpa pincome program, ll

test_that("tobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"gpa.dta\"",
      "tobit gpa2 hsgpa pincome program, ll"
    )
    , data = c("gpa")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tobit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+4,000")
  expect_manual_output_match(res, "hsgpa\\s+\\.6586311\\s+\\.0128699\\s+51\\.18\\s+0\\.000\\s+\\.633399\\s+\\.6838632")
  expect_manual_output_match(res, "pincome\\s+\\.3159297\\s+\\.0074568\\s+42\\.37\\s+0\\.000\\s+\\.3013103\\s+\\.3305491")
  expect_manual_output_match(res, "program\\s+\\.5554416\\s+\\.0147468\\s+37\\.67\\s+0\\.000\\s+\\.5265297\\s+\\.5843535")
})

