# Stata 19 Base Reference Manual — ziologitpostestimation
# https://www.stata.com/manuals/rziologitpostestimation.pdf
#
# Example 1:
#   use "tobacco.dta"
#   ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)
#   margins, predict(pns) dydx(female) at(education = 17 parent = 1)
#
# Example 2:
#   margins, predict(pcond1 outcome(0)) at(income = (1/6)) noatlegend

test_that("ziologitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"tobacco.dta\"",
      "ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)",
      "margins, predict(pns) dydx(female) at(education = 17 parent = 1)"
    )
    , data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+15,000")
  expect_manual_output_match(res, "Female\\s+\\.085421\\s+\\.010096\\s+8\\.46\\s+0\\.000\\s+\\.0656333\\s+\\.1052087")
})

test_that("ziologitpostestimation: example 2 conditional zero probabilities", {
  res <- run_manual_example(
    c(
      'use "tobacco.dta", clear',
      "ziologit tobacco education income age i.female, inflate(education income age i.female i.parent i.religion)",
      "margins, predict(pcond1 outcome(0)) at(income = (1/6)) noatlegend"
    ),
    data = c("tobacco")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+15,000")
  expect_manual_output_match(res, "^\\s*Model\\s+VCE:\\s+OIM\\s*$")
  expect_manual_output_match(res, "^\\s*Expression:\\s+Pr\\(tobacco=0\\|susceptible=1\\),\\s+predict\\(pcond1\\s+outcome\\(0\\)\\)\\s*$")
  expect_false(any(grepl("1\\._at:", res$lines, perl = TRUE)), info = paste("noatlegend should suppress _at legend\n", res$output))
  expect_manual_output_match(res, "^\\s*1\\s+\\.5923634\\s+\\.0027586\\s+214\\.73\\s+0\\.000\\s+\\.5869566\\s+\\.5977702")
  expect_manual_output_match(res, "^\\s*2\\s+\\.5393818\\s+\\.0025948\\s+207\\.87\\s+0\\.000\\s+\\.534296\\s+\\.5444676")
  expect_manual_output_match(res, "^\\s*3\\s+\\.4854668\\s+\\.0024651\\s+196\\.94\\s+0\\.000\\s+\\.4806354\\s+\\.4902982")
  expect_manual_output_match(res, "^\\s*4\\s+\\.4306299\\s+\\.0023953\\s+179\\.78\\s+0\\.000\\s+\\.4259352\\s+\\.4353245")
  expect_manual_output_match(res, "^\\s*5\\s+\\.3741538\\s+\\.0024547\\s+152\\.42\\s+0\\.000\\s+\\.3693427\\s+\\.3789649")
  expect_manual_output_match(res, "^\\s*6\\s+\\.3152985\\s+\\.0026294\\s+119\\.91\\s+0\\.000\\s+\\.3101449\\s+\\.320452")
})

