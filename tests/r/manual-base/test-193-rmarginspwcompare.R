# Stata 19 Base Reference Manual — marginspwcompare
# https://www.stata.com/manuals/rmarginspwcompare.pdf
#
#   use "nhanes2.dta"
#   logistic highbp region##c.bmi
#   margins region, pwcompare
#   margins region, pwcompare(group)
#   margins region, pwcompare(group) mcompare(bonferroni)

test_that("marginspwcompare: manual example output", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "logistic highbp region##c.bmi",
      "margins region, pwcompare",
      "margins region, pwcompare(group)",
      "margins region, pwcompare(group) mcompare(bonferroni)"
    ),
    data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Pairwise\\s+comparisons\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+10,351")
  # Pairwise contrast rows
  expect_manual_output_match(res, "MW vs NE\\s+-\\.0377194\\s+\\.0133571\\s+-\\.0638987\\s+-\\.01154")
  expect_manual_output_match(res, "S vs NE\\s+-\\.0156843\\s+\\.0133986\\s+-\\.041945\\s+\\.0105764")
  expect_manual_output_match(res, "W vs NE\\s+-\\.006873\\s+\\.0136595\\s+-\\.0336451\\s+\\.019899")
  expect_manual_output_match(res, "S vs MW\\s+\\.0220351\\s+\\.0124564\\s+-\\.0023789\\s+\\.0464492")
  expect_manual_output_match(res, "W vs MW\\s+\\.0308463\\s+\\.0127366\\s+\\.0058831\\s+\\.0558096")
  expect_manual_output_match(res, "W vs S\\s+\\.0088112\\s+\\.0127801\\s+-\\.0162373\\s+\\.0338598")
  # Unadjusted group labels
  expect_manual_output_match(res, "NE\\s+\\.4388358\\s+\\.010069\\s+B")
  expect_manual_output_match(res, "MW\\s+\\.4011164\\s+\\.0087764\\s+A")
  expect_manual_output_match(res, "S\\s+\\.4231516\\s+\\.0088395\\s+AB")
  expect_manual_output_match(res, "W\\s+\\.4319628\\s+\\.0092301\\s+B")
  # Bonferroni group table (W becomes AB)
  expect_manual_output_match(res, "region\\s+6")
  expect_manual_output_match(res, "W\\s+\\.4319628\\s+\\.0092301\\s+AB")
})
