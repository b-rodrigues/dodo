# Stata 19 Base Reference Manual — dtable
# https://www.stata.com/manuals/rdtable.pdf
#
# First worked example creates a basic "Table 1" from nhanes2l.dta:
#   use https://www.stata-press.com/data/r19/nhanes2l
#   dtable bpsystol age weight i.race i.hlthstat

test_that("dtable: first manual example basic descriptive table", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "dtable bpsystol age weight i.race i.hlthstat"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Summary")
  expect_manual_output_match(res, "N\\s+10,351")
  expect_manual_output_match(res, "Systolic blood pressure\\s+130\\.882\\s+\\(23\\.333\\)")
  expect_manual_output_match(res, "Age \\(years\\)\\s+47\\.580\\s+\\(17\\.215\\)")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+71\\.898\\s+\\(15\\.356\\)")
  expect_manual_output_match(res, "White\\s+9,065\\s+\\(87\\.6%\\)")
  expect_manual_output_match(res, "Black\\s+1,086\\s+\\(10\\.5%\\)")
  expect_manual_output_match(res, "Other\\s+200\\s+\\(1\\.9%\\)")
  expect_manual_output_match(res, "Excellent\\s+2,407\\s+\\(23\\.3%\\)")
  expect_manual_output_match(res, "Very good\\s+2,591\\s+\\(25\\.1%\\)")
  expect_manual_output_match(res, "Good\\s+2,938\\s+\\(28\\.4%\\)")
  expect_manual_output_match(res, "Fair\\s+1,670\\s+\\(16\\.2%\\)")
  expect_manual_output_match(res, "Poor\\s+729\\s+\\(7\\.1%\\)")
})

test_that("dtable: R oracle reproduces the nhanes2l summary statistics", {
  d <- haven::read_dta(manual_data_path("nhanes2l"))
  expect_equal(nrow(d), 10351)
  expect_equal(mean(as.numeric(d$bpsystol)), 130.882, tolerance = 5e-4)
  expect_equal(sd(as.numeric(d$bpsystol)), 23.333, tolerance = 5e-4)
  expect_equal(mean(as.numeric(d$age)), 47.580, tolerance = 5e-4)
  expect_equal(sd(as.numeric(d$age)), 17.215, tolerance = 5e-4)
  expect_equal(mean(as.numeric(d$weight)), 71.898, tolerance = 5e-4)
  expect_equal(sd(as.numeric(d$weight)), 15.356, tolerance = 5e-4)

  race <- as.numeric(table(as.integer(d$race)))
  expect_equal(race, c(9065, 1086, 200))
  expect_equal(race / nrow(d) * 100, c(87.6, 10.5, 1.9),
               tolerance = 5e-2)
  health <- as.numeric(table(as.integer(d$hlthstat)))
  expect_equal(health, c(2407, 2591, 2938, 1670, 729))
  expect_equal(health / nrow(d) * 100, c(23.3, 25.1, 28.4, 16.2, 7.1),
               tolerance = 5e-2)
})
