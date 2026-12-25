# Stata 19 Base Reference Manual — dstdize
# https://www.stata.com/manuals/rdstdize.pdf
#
# Example 1 directly standardizes 1962 mortality rates for Panama and Sweden
# using the standard age distribution in 1962.dta:
#   use mortality, clear
#   dstdize deaths pop age_cat, by(nation) using(1962)

test_that("dstdize: manual example 1 direct standardization of Sweden and Panama", {
  res <- run_manual_example(
    c(
      'use "mortality.dta", clear',
      "dstdize deaths pop age_cat, by(nation) using(1962)"
    ),
    data = c("mortality", "1962")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Direct standardization")
  expect_manual_output_match(res, "-> nation = Panama")
  expect_manual_output_match(res, "0[-–]\\s*29\\s+741,000\\s+3,904\\s+0\\.689\\s+0\\.0053\\s+0\\.350\\s+0\\.0018")
  expect_manual_output_match(res, "30[-–]\\s*59\\s+275,000\\s+1,421\\s+0\\.256\\s+0\\.0052\\s+0\\.350\\s+0\\.0018")
  expect_manual_output_match(res, "60\\+\\s+59,000\\s+2,456\\s+0\\.055\\s+0\\.0416\\s+0\\.300\\s+0\\.0125")
  expect_manual_output_match(res, "Total:\\s+1,075,000\\s+7,781")
  expect_manual_output_match(res, "Adjusted cases =\\s+17,351\\.2")
  expect_manual_output_match(res, "Crude rate =\\s+0\\.0072")
  expect_manual_output_match(res, "Adjusted rate =\\s+0\\.0161")
  expect_manual_output_match(res, "95% conf\\. interval:\\s+\\[0\\.0156, 0\\.0166\\]")
  expect_manual_output_match(res, "-> nation = Sweden")
  expect_manual_output_match(res, "Total:\\s+7,496,000\\s+73,555")
  expect_manual_output_match(res, "Adjusted cases =\\s+115,032\\.5")
  expect_manual_output_match(res, "Summary of study populations")
  expect_manual_output_match(res, "Panama\\s+1,075,000\\s+0\\.007238\\s+0\\.016141\\s+0\\.015645\\s+0\\.016637")
  expect_manual_output_match(res, "Sweden\\s+7,496,000\\s+0\\.009813\\s+0\\.015346\\s+0\\.015235\\s+0\\.015457")
})

test_that("dstdize: R oracle reproduces direct standardized rates and confidence intervals", {
  m <- haven::read_dta(manual_data_path("mortality"))
  st <- haven::read_dta(manual_data_path("1962"))
  w <- as.numeric(st$population)

  direct <- function(nation) {
    z <- m[as.character(m$nation) == nation, ]
    ord <- match(as.integer(z$age_category), as.integer(st$age_category))
    ww <- w[ord]
    pop <- as.numeric(z$population)
    deaths <- as.numeric(z$deaths)
    rate <- deaths / pop
    adj <- sum(ww * rate)
    se <- sqrt(sum(ww^2 * rate * (1 - rate) / pop))
    zq <- qnorm(0.975)
    c(
      pop = sum(pop), cases = sum(deaths), crude = sum(deaths) / sum(pop),
      adjusted = adj, adj_cases = adj * sum(pop),
      lb = adj - zq * se, ub = adj + zq * se
    )
  }

  panama <- direct("Panama")
  expect_equal(unname(panama["pop"]), 1075000)
  expect_equal(unname(panama["cases"]), 7781)
  expect_equal(unname(panama["crude"]), 0.0072381, tolerance = 5e-7)
  expect_equal(unname(panama["adjusted"]), 0.0161407, tolerance = 5e-7)
  expect_equal(unname(panama["adj_cases"]), 17351.2, tolerance = 0.1)
  expect_equal(unname(panama[c("lb", "ub")]), c(0.015645, 0.016637),
               tolerance = 2e-5)

  sweden <- direct("Sweden")
  expect_equal(unname(sweden["pop"]), 7496000)
  expect_equal(unname(sweden["cases"]), 73555)
  expect_equal(unname(sweden["crude"]), 0.0098126, tolerance = 5e-7)
  expect_equal(unname(sweden["adjusted"]), 0.0153459, tolerance = 5e-7)
  expect_equal(unname(sweden["adj_cases"]), 115032.5, tolerance = 0.1)
  expect_equal(unname(sweden[c("lb", "ub")]), c(0.015235, 0.015457),
               tolerance = 2e-5)
})
