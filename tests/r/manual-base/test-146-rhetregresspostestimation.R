# Stata 19 Base Reference Manual — hetregress postestimation
# https://www.stata.com/manuals/rhetregresspostestimation.pdf
#
# Example 1 predicts heteroskedastic standard deviations after two-step GLS and
# summarizes them by sex:
#   hetregress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac),
#       het(i.female) twostep
#   predict sigma, sigma
#   tabulate female, summarize(sigma)
#
# Example 2 computes adjusted mean salaries with margins:
#   margins female, atmeans

test_that("hetregress postestimation: manual example 1 predicted heteroskedastic sigma", {
  res <- run_manual_example(
    c(
      'use "salary.dta", clear',
      "hetregress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac), het(i.female) twostep",
      "predict sigma, sigma",
      "tabulate female, summarize(sigma)"
    ),
    data = "salary"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Summary of Heteroskedastic standard")
  expect_manual_output_match(res, "deviation")
  expect_manual_output_match(res, "1 = female;")
  expect_manual_output_match(res, "0 = male\\s+Mean\\s+Std\\. dev\\.\\s+Freq\\.")
  expect_manual_output_match(res, "0\\s+7741\\.8481\\s+0\\s+511")
  expect_manual_output_match(res, "1\\s+5828\\.6973\\s+0\\s+214")
  expect_manual_output_match(res, "Total\\s+7177\\.1388\\s+873\\.22924\\s+725")
})

test_that("hetregress postestimation: manual example 2 adjusted marginal means", {
  res <- run_manual_example(
    c(
      'use "salary.dta", clear',
      "hetregress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac), het(i.female) twostep",
      "margins female, atmeans"
    ),
    data = "salary"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 725")
  expect_manual_output_match(res, "Model VCE: Conventional")
  expect_manual_output_match(res, "Expression: Linear prediction, predict\\(\\)")
  expect_manual_output_match(res, "At: priorexp = 2\\.89931 \\(mean\\)")
  expect_manual_output_match(res, "yrrank\\s+=\\s+7\\.397241 \\(mean\\)")
  expect_manual_output_match(res, "yrbg\\s+=\\s+12\\.52966 \\(mean\\)")
  expect_manual_output_match(res, "salfac\\s+=\\s+\\.9399862 \\(mean\\)")
  expect_manual_output_match(res, "0\\s+49036\\.29\\s+420\\.3711\\s+116\\.65\\s+0\\.000\\s+48212\\.37\\s+49860\\.2")
  expect_manual_output_match(res, "1\\s+43822\\.74\\s+569\\.9368\\s+76\\.89\\s+0\\.000\\s+42705\\.69\\s+44939\\.8")
})

test_that("hetregress postestimation: R oracle validates salary means and group counts", {
  s <- as.data.frame(haven::read_dta(manual_data_path("salary")))
  expect_equal(dim(s), c(725, 13))
  expect_equal(as.integer(table(s$female)), c(511, 214))
  expect_equal(mean(s$priorexp), 2.89931, tolerance = 5e-6)
  expect_equal(mean(s$yrrank), 7.397241, tolerance = 5e-6)
  expect_equal(mean(s$yrbg), 12.52966, tolerance = 5e-6)
  expect_equal(mean(s$salfac), 0.9399862, tolerance = 5e-6)
})
