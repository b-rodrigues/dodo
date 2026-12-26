# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style showempty
# https://www.stata.com/manuals/tablescollectstyleshowempty.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . replace agegrp = . if race==3 & agegrp==6
#   . quietly: collect _r_b: regress bpsystol agegrp#race
#   . collect style showempty on
#   . collect layout (colname) (result)
# Displays the empty cell as 70+ # Other = 0, table 19 x 1.
#   . collect style showempty off
#   . collect preview
# Hides the 70+ # Other row.

test_that("collectstyleshowempty: manual example on displays empty interaction cells", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "replace agegrp = . if race==3 & agegrp==6",
      "quietly: collect _r_b: regress bpsystol agegrp#race",
      "collect style showempty on",
      'display "COLL=" s(collection)',
      "collect layout (colname) (result)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "11 real changes made")
  expect_manual_output_match(res, "Table 1: 19 x 1")
  expect_manual_output_match(res, "20[-–]\\s*29 # White\\s+0")
  expect_manual_output_match(res, "20[-–]\\s*29 # Black\\s+-\\.2656245")
  expect_manual_output_match(res, "20[-–]\\s*29 # Other\\s+-5\\.154448")
  expect_manual_output_match(res, "30[-–]\\s*39 # White\\s+2\\.448515")
  expect_manual_output_match(res, "60[-–]\\s*69 # Other\\s+34\\.57295")
  expect_manual_output_match(res, "70\\+ # White\\s+30\\.24816")
  expect_manual_output_match(res, "70\\+ # Black\\s+33\\.6855")
  expect_manual_output_match(res, "70\\+ # Other\\s+0")
  expect_manual_output_match(res, "Intercept\\s+117\\.5104")
})

test_that("collectstyleshowempty: off hides the empty interaction cell", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "replace agegrp = . if race==3 & agegrp==6",
      "quietly: collect _r_b: regress bpsystol agegrp#race",
      "collect style showempty off",
      "collect layout (colname) (result)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "70\\+ # White\\s+30\\.24816")
  expect_manual_output_match(res, "70\\+ # Black\\s+33\\.6855")
  expect_manual_output_match(res, "Intercept\\s+117\\.5104")
  expect_manual_output_no_match(res, "70\\+ # Other")
})

test_that("collectstyleshowempty: R oracle confirms the cell differences from the base cell", {
  d <- manual_read_df("nhanes2")
  d$agegrp[d$race == 3 & d$agegrp == 6] <- NA
  base_mean <- mean(d$bpsystol[d$agegrp == 1 & d$race == 1], na.rm = TRUE)
  expect_equal(base_mean, 117.5104, tolerance = 5e-4)
  cell_black <- mean(d$bpsystol[d$agegrp == 1 & d$race == 2], na.rm = TRUE)
  expect_equal(cell_black - base_mean, -0.2656245, tolerance = 5e-5)
  cell_avg <- mean(d$bpsystol[d$agegrp == 2 & d$race == 1], na.rm = TRUE)
  expect_equal(cell_avg - base_mean, 2.448515, tolerance = 5e-5)
})
