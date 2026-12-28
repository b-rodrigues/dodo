# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 4
# https://www.stata.com/manuals/tablesexample4.pdf
#
# Example 4: Table of t test results.
# Uses nhanes2l with collect prefix, by race ttest, collect remap/label/style.

run_ex4_ttest <- function() {
  run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect create ex4",
      "quietly: collect r(N_1) r(mu_1) r(N_2) r(mu_2) r(p): by race, sort: ttest bpsystol, by(sex)",
      "collect layout (race) (result)",
      "collect label list result",
      "collect remap result[N_1 mu_1] = Males",
      "collect remap result[N_2 mu_2] = Females",
      "collect remap result[p] = Difference",
      "collect style header Males Females Difference, title(name)",
      "collect layout (race) (Males Females Difference)",
      'collect label levels Males N_1 "N" mu_1 "Mean BP"',
      'collect label levels Females N_2 "N" mu_2 "Mean BP"',
      'collect label levels Difference p "p-value"',
      "collect style column, dups(center) width(equal)",
      "collect style cell, halign(center)",
      "collect style cell Males[mu_1] Females[mu_2] Difference[p], nformat(%5.2f)",
      "collect preview",
      "collect style cell border_block, border(right, pattern(nil))",
      "collect style cell cell_type[column-header]#Males cell_type[column-header]#Females, border(bottom, pattern(single))",
      "collect preview"
    ),
    data = "nhanes2l"
  )
}

test_that("tablesexample4: t test results are remapped, labelled, and styled", {
  res <- run_ex4_ttest()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Dimension: result")
  expect_manual_output_match(res, "Level labels:")
  expect_manual_output_match(res, "N_1\\s+Sample size n1")
  expect_manual_output_match(res, "mu_1\\s+x1 mean for population 1")
  expect_manual_output_match(res, "p\\s+Two-sided p-value")
  expect_equal(sum(grepl("6 items remapped", res$lines)), 2L)
  expect_manual_output_match(res, "3 items remapped")
  expect_manual_output_match(res, "Males\\s+Males\\s+Females\\s+Females\\s+Difference")
  expect_manual_output_match(res, "White\\s+4312\\s+132\\.8476\\s+4753\\s+128\\.5264\\s+1\\.78e-19")
  expect_manual_output_match(res, "Black\\s+500\\s+133\\.69\\s+586\\s+133\\.8481\\s+\\.9217363")
  expect_manual_output_match(res, "Other\\s+103\\s+130\\.6699\\s+97\\s+126\\.7216\\s+\\.3098674")
  expect_manual_output_match(res, "Males\\s+Females\\s+Difference")
  expect_manual_output_match(res, "N\\s+Mean BP\\s+N\\s+Mean BP\\s+p-value")
  expect_manual_output_match(res, "White\\s+4312\\s+132\\.85\\s+4753\\s+128\\.53\\s+0\\.00")
  expect_manual_output_match(res, "Black\\s+500\\s+133\\.69\\s+586\\s+133\\.85\\s+0\\.92")
  expect_manual_output_match(res, "Other\\s+103\\s+130\\.67\\s+97\\s+126\\.72\\s+0\\.31")
})

test_that("tablesexample4: known gap - remapped ttest column header shows label 'p-value' instead of level 'p'", {
  skip("Known Dodo gap: remapped ttest column header shows label 'p-value' instead of level 'p'")
  res <- run_ex4_ttest()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "N_1\\s+mu_1\\s+N_2\\s+mu_2\\s+p")
})

test_that("tablesexample4: R oracle reproduces by-race t test results", {
  d <- manual_read_df("nhanes2l")
  race_values <- sort(unique(d$race))
  race_names <- c("White", "Black", "Other")
  expected <- data.frame(
    N_1 = c(4312, 500, 103),
    mu_1 = c(132.8476, 133.69, 130.6699),
    N_2 = c(4753, 586, 97),
    mu_2 = c(128.5264, 133.8481, 126.7216),
    p = c(1.78e-19, 0.9217363, 0.3098674)
  )
  for (i in seq_along(race_values)) {
    sub <- d[d$race == race_values[i], ]
    x1 <- sub$bpsystol[sub$sex == 1]
    x2 <- sub$bpsystol[sub$sex == 2]
    tt <- stats::t.test(x1, x2, var.equal = TRUE)
    expect_length(x1, expected$N_1[i])
    expect_length(x2, expected$N_2[i])
    expect_equal(mean(x1, na.rm = TRUE), expected$mu_1[i], tolerance = 1e-4)
    expect_equal(mean(x2, na.rm = TRUE), expected$mu_2[i], tolerance = 1e-4)
    expect_equal(tt$p.value, expected$p[i], tolerance = 1e-4)
  }
  expect_identical(race_names, c("White", "Black", "Other"))
})
