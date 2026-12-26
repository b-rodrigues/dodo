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
  expect_manual_output_match(res, "Deviance goodness-of-fit\\s*=\\s*12\\.13237")
  expect_manual_output_match(res, "Prob > chi2\\(4\\)\\s*=\\s*0\\.0164")
  expect_manual_output_match(res, "Pearson goodness-of-fit\\s*=\\s*11\\.15533")
  expect_manual_output_match(res, "Prob > chi2\\(4\\)\\s*=\\s*0\\.0249")
  expect_manual_output_match(res, "Deviance goodness-of-fit\\s*=\\s*\\.0773491")
  expect_manual_output_match(res, "Prob > chi2\\(1\\)\\s*=\\s*0\\.7809")
  expect_manual_output_match(res, "Pearson goodness-of-fit\\s*=\\s*\\.0773885")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*1\\.56")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.2117")
  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*4\\.73")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0938")
  expect_manual_output_match(res, "1\\.\\s+32\\s+\\.6891766")
  expect_manual_output_match(res, "6\\.\\s+2\\s+\\.227953")
  expect_manual_output_match(res, "10\\.\\s+31\\s+\\.5475718")
})

