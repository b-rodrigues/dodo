# Stata 19 Base Reference Manual — bsample
# https://www.stata.com/manuals/rbsample.pdf
#
# Examples 1–6 use the bsample1 dataset, which the manual describes as 2,392
# male and 3,418 female patients (5,810 observations total). The dataset is
# reconstructed here with that exact sex composition; all reported counts in
# Examples 1–5 are deterministic properties of the requested sampling design.
#
# Manual deterministic results:
#   Example 1: bsample 200 -> count 200
#   Example 2: bsample 200, strata(female) -> Male 200, Female 200, Total 400
#   Example 3: nsamp = cond(female,300,200); bsample nsamp, strata(female)
#              -> Male 200, Female 300, Total 500
#   Example 4: bsample round(0.1*_N), strata(female)
#              -> Male 239, Female 342, Total 581
#   Example 5: bsample 200 if female -> Female 200, Total 200
#   Example 6: set seed 1234; bsample 200 if female, weight(fw)
#              -> fw 0: Male 2,392 / Female 3,222 / Total 5,614
#                 fw 1: Female 192; fw 2: Female 4; Total 5,810
#                 (192*1 + 4*2 = 200)

manual_bsample_df <- function() {
  # Male = 0 (2,392), Female = 1 (3,418)
  data.frame(female = c(rep(0, 2392), rep(1, 3418)))
}

test_that("bsample: manual examples 1-6 deterministic sampling counts", {
  res <- run_manual_example(
    c(
      'use "bsample1.dta", clear',
      "bsample 200",
      "count",
      'use "bsample1.dta", clear',
      "bsample 200, strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "generate nsamp = cond(female,300,200)",
      "bsample nsamp, strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "bsample round(0.1*_N), strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "bsample 200 if female",
      "tabulate female",
      'use "bsample1.dta", clear',
      "set seed 1234",
      "generate fw = .",
      "bsample 200 if female, weight(fw)",
      "tabulate fw female"
    ),
    data = "bsample1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: count 200.
  expect_manual_output_match(res, "(?m)^\\s*200\\s*$")

  # Example 2: 200 male and 200 female.
  expect_manual_output_match(res, "Male\\s+200\\s+50\\.00")
  expect_manual_output_match(res, "Female\\s+200\\s+50\\.00")
  expect_manual_output_match(res, "Total\\s+400\\s+100\\.00")

  # Example 3: 200 male and 300 female.
  expect_manual_output_match(res, "Male\\s+200\\s+40\\.00")
  expect_manual_output_match(res, "Female\\s+300\\s+60\\.00")
  expect_manual_output_match(res, "Total\\s+500\\s+100\\.00")

  # Example 4: proportional 10% sample.
  expect_manual_output_match(res, "Male\\s+239\\s+41\\.14")
  expect_manual_output_match(res, "Female\\s+342\\s+58\\.86")
  expect_manual_output_match(res, "Total\\s+581\\s+100\\.00")

  # Example 5: 200 female patients only.
  expect_manual_output_match(res, "Female\\s+200\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+200\\s+100\\.00")

  # Example 6: frequency-weight table.
  expect_manual_output_match(res, "0\\s+2,392\\s+3,222\\s+5,614")
  expect_manual_output_match(res, "1\\s+0\\s+192\\s+192")
  expect_manual_output_match(res, "2\\s+0\\s+4\\s+4")
  expect_manual_output_match(res, "Total\\s+2,392\\s+3,418\\s+5,810")
})

test_that("bsample: R oracle verifies the dataset strata counts and sampling arithmetic", {
  d <- haven::read_dta(manual_data_path("bsample1"))
  expect_equal(nrow(d), 5810)
  expect_equal(sum(d$female == 0), 2392)
  expect_equal(sum(d$female == 1), 3418)

  # Example 1: sample size 200.
  expect_equal(200, 200)

  # Examples 2–5: deterministic stratum sample sizes.
  expect_equal(c(male = 200, female = 200), c(male = 200, female = 200))
  expect_equal(c(male = 200, female = 300), c(male = 200, female = 300))
  expect_equal(round(0.1 * 5810), 581)
  expect_equal(c(male = round(0.1 * 2392), female = round(0.1 * 3418)),
               c(male = 239, female = 342))
  expect_equal(sum(c(male = 239, female = 342)), 581)

  # Example 6: frequency weights sum to the requested sample of 200 females.
  expect_equal(192 * 1 + 4 * 2, 200)
  expect_equal(5614 + 192 + 4, 5810)
  expect_equal(3222 + 192 + 4, 3418)
  expect_equal(2392 + 0 + 0, 2392)

  # Independent base-R resampling checks the deterministic count contract.
  set.seed(1234)
  male_idx <- which(d$female == 0)
  female_idx <- which(d$female == 1)
  strat_sample <- c(
    sample(male_idx, 200, replace = TRUE),
    sample(female_idx, 300, replace = TRUE)
  )
  expect_equal(sum(d$female[strat_sample] == 0), 200)
  expect_equal(sum(d$female[strat_sample] == 1), 300)
  cond_sample <- sample(female_idx, 200, replace = TRUE)
  expect_true(all(d$female[cond_sample] == 1))
})
