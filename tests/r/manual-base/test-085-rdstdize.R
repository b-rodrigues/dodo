# Stata 19 Base Reference Manual — dstdize & istdize
# https://www.stata.com/manuals/rdstdize.pdf
#
# Example 1: Direct standardization of 1962 mortality rates for Panama and Sweden
#   use "mortality.dta", clear
#   describe
#   list, sepby(nation) abbrev(12) divider
#   collapse (sum) pop deaths, by(nation)
#   list, abbrev(10) divider
#   generate crude = deaths/pop
#   list, abbrev(10) divider
#   use "1962.dta", clear
#   list, abbrev(12) divider
#   save 1962, replace
#   use "mortality.dta", clear
#   generate crude=deaths/pop
#   drop pop
#   merge m:1 age_cat using 1962
#   list, sepby(age_category) abbrev(12)
#   generate product = crude*pop
#   by nation, sort: egen adj_rate = sum(product)
#   drop _merge
#   list, sepby(nation)
#   use "mortality.dta", clear
#   dstdize deaths pop age_cat, by(nation) using(1962)
#
# Example 2: Individual-level data with print, level(90), and if
#   use "hbp.dta", clear
#   describe
#   generate pop = 1
#   dstdize hbp pop age race sex if year==1990 | year==1992, by(city year) print level(90)
#
# Example 3: Indirect standardization with istdize
#   use "popkahn.dta", clear
#   list age pop deaths rate, sep(4)
#   use "kahn.dta", clear
#   list, sep(4)
#   istdize death pop age using popkahn, by(state) pop(deaths pop) print

test_that("dstdize: manual example 1 hand calculation with collapse and merge", {
  res <- run_manual_example(
    c(
      'use "mortality.dta", clear',
      "describe",
      "list, sepby(nation) abbrev(12) divider",
      "collapse (sum) pop deaths, by(nation)",
      "list, abbrev(10) divider",
      "generate crude = deaths/pop",
      "list, abbrev(10) divider",
      'use "1962.dta", clear',
      "list, abbrev(12) divider",
      "save 1962, replace",
      'use "mortality.dta", clear',
      "generate crude=deaths/pop",
      "drop pop",
      "merge m:1 age_cat using 1962",
      "list, sepby(age_category) abbrev(12)",
      "generate product = crude*pop",
      "by nation, sort: egen adj_rate = sum(product)",
      "drop _merge",
      "list, sepby(nation)"
    ),
    data = c("mortality", "1962")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+6")
  expect_manual_output_match(res, "Variables:\\s+4")
  expect_manual_output_match(res, "Panama\\s+1,075,000\\s+7,781\\s+\\.0072381")
  expect_manual_output_match(res, "Sweden\\s+7,496,000\\s+73,555\\s+\\.0098126")
  expect_manual_output_match(res, "Not matched\\s+0")
  expect_manual_output_match(res, "Matched\\s+6\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "Panama.*\\.0161407")
  expect_manual_output_match(res, "Sweden.*\\.0153459")
})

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
  expect_manual_output_match(res, "0[-–]\\s*29\\s+3,145,000\\s+3,523\\s+0\\.420\\s+0\\.0011\\s+0\\.350\\s+0\\.0004")
  expect_manual_output_match(res, "30[-–]\\s*59\\s+3,057,000\\s+10,928\\s+0\\.408\\s+0\\.0036\\s+0\\.350\\s+0\\.0013")
  expect_manual_output_match(res, "60\\+\\s+1,294,000\\s+59,104\\s+0\\.173\\s+0\\.0457\\s+0\\.300\\s+0\\.0137")
  expect_manual_output_match(res, "Total:\\s+7,496,000\\s+73,555")
  expect_manual_output_match(res, "Adjusted cases =\\s+115,032\\.5")
  expect_manual_output_match(res, "Crude rate =\\s+0\\.0098")
  expect_manual_output_match(res, "Adjusted rate =\\s+0\\.0153")
  expect_manual_output_match(res, "95% conf\\. interval:\\s+\\[0\\.0152, 0\\.0155\\]")
  expect_manual_output_match(res, "Summary of study populations")
  expect_manual_output_match(res, "Panama\\s+1,075,000\\s+0\\.007238\\s+0\\.016141\\s+0\\.015645\\s+0\\.016637")
  expect_manual_output_match(res, "Sweden\\s+7,496,000\\s+0\\.009813\\s+0\\.015346\\s+0\\.015235\\s+0\\.015457")
})

test_that("dstdize: manual example 1 stored r() results", {
  res <- run_manual_example(
    c(
      'use "mortality.dta", clear',
      "quietly dstdize deaths pop age_cat, by(nation) using(1962)",
      'display "R_K=" r(k)',
      'display "R_BY=" r(by)',
      'display "R_C1=" r(c1)',
      'display "R_C2=" r(c2)',
      'display "N1=" el(r(Nobs),1,1)',
      'display "N2=" el(r(Nobs),1,2)',
      'display "CRUDE1=" %10.6f el(r(crude),1,1)',
      'display "CRUDE2=" %10.6f el(r(crude),1,2)',
      'display "ADJ1=" %10.6f el(r(adj),1,1)',
      'display "ADJ2=" %10.6f el(r(adj),1,2)',
      'display "LB1=" %10.6f el(r(lb_adj),1,1)',
      'display "UB1=" %10.6f el(r(ub_adj),1,1)',
      'display "LB2=" %10.6f el(r(lb_adj),1,2)',
      'display "UB2=" %10.6f el(r(ub_adj),1,2)'
    ),
    data = c("mortality", "1962")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_K"), 2)
  expect_identical(manual_tag(res, "R_BY"), "nation")
  expect_identical(manual_tag(res, "R_C1"), "Panama")
  expect_identical(manual_tag(res, "R_C2"), "Sweden")
  expect_equal(manual_num(res, "N1"), 1075000)
  expect_equal(manual_num(res, "N2"), 7496000)
  expect_equal(manual_num(res, "CRUDE1"), 0.007238, tolerance = 1e-6)
  expect_equal(manual_num(res, "CRUDE2"), 0.009813, tolerance = 1e-6)
  expect_equal(manual_num(res, "ADJ1"), 0.016141, tolerance = 1e-6)
  expect_equal(manual_num(res, "ADJ2"), 0.015346, tolerance = 1e-6)
  expect_equal(manual_num(res, "LB1"), 0.015645, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB1"), 0.016637, tolerance = 1e-6)
  expect_equal(manual_num(res, "LB2"), 0.015235, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB2"), 0.015457, tolerance = 1e-6)
})

test_that("dstdize: manual example 2 individual-level hbp with print and level(90)", {
  res <- run_manual_example(
    c(
      'use "hbp.dta", clear',
      "describe",
      "generate pop = 1",
      "dstdize hbp pop age race sex if year==1990 | year==1992, by(city year) print level(90)"
    ),
    data = c("hbp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+1,130")
  expect_manual_output_match(res, "Standard population")
  expect_manual_output_match(res, "Total:\\s+455")
  expect_manual_output_match(res, "\\(6 observations excluded because of missing values\\)")
  expect_manual_output_match(res, "Direct standardization")
  expect_manual_output_match(res, "-> city year = 1 1990")
  expect_manual_output_match(res, "Adjusted cases =\\s+2\\.0")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0074, 0\\.0761\\]")
  expect_manual_output_match(res, "-> city year = 1 1992")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0000, 0\\.0226\\]")
  expect_manual_output_match(res, "-> city year = 2 1990")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0091, 0\\.0807\\]")
  expect_manual_output_match(res, "-> city year = 2 1992")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0025, 0\\.0260\\]")
  expect_manual_output_match(res, "-> city year = 3 1990")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0501, 0\\.1268\\]")
  expect_manual_output_match(res, "-> city year = 3 1992")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0253, 0\\.0674\\]")
  expect_manual_output_match(res, "-> city year = 5 1990")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0020, 0\\.0426\\]")
  expect_manual_output_match(res, "-> city year = 5 1992")
  expect_manual_output_match(res, "90% conf\\. interval:\\s+\\[0\\.0505, 0\\.0505\\]")
  expect_manual_output_match(res, "Summary of study populations")
  expect_manual_output_match(res, "1990\\s+47\\s+0\\.063830\\s+0\\.041758\\s+0\\.007427\\s+0\\.076089")
  expect_manual_output_match(res, "1992\\s+56\\s+0\\.017857\\s+0\\.008791\\s+0\\.000000\\s+0\\.022579")
  expect_manual_output_match(res, "1990\\s+64\\s+0\\.046875\\s+0\\.044898\\s+0\\.009072\\s+0\\.080724")
  expect_manual_output_match(res, "1992\\s+67\\s+0\\.029851\\s+0\\.014286\\s+0\\.002537\\s+0\\.026035")
  expect_manual_output_match(res, "1990\\s+69\\s+0\\.159420\\s+0\\.088453\\s+0\\.050093\\s+0\\.126813")
  expect_manual_output_match(res, "1992\\s+37\\s+0\\.189189\\s+0\\.046319\\s+0\\.025271\\s+0\\.067366")
  expect_manual_output_match(res, "1990\\s+46\\s+0\\.043478\\s+0\\.022344\\s+0\\.002044\\s+0\\.042644")
  expect_manual_output_match(res, "1992\\s+69\\s+0\\.014493\\s+0\\.050549\\s+0\\.050549\\s+0\\.050549")
})

test_that("dstdize: manual example 3 indirect standardization (istdize)", {
  res <- run_manual_example(
    c(
      'use "popkahn.dta", clear',
      "list age pop deaths rate, sep(4)",
      'use "kahn.dta", clear',
      "list, sep(4)",
      "istdize death pop age using popkahn, by(state) pop(deaths pop) print"
    ),
    data = c("popkahn", "kahn")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Standard population")
  expect_manual_output_match(res, "Crude rate =\\s+0\\.00945")
  expect_manual_output_match(res, "Indirect standardization")
  expect_manual_output_match(res, "-> state = California")
  expect_manual_output_match(res, "Total:\\s+19,953,000\\s+178,078\\.73")
  expect_manual_output_match(res, "Observed cases =\\s+166,285")
  expect_manual_output_match(res, "SMR \\(Obs/Exp\\) =\\s+0\\.93")
  expect_manual_output_match(res, "SMR exact 95% conf\\. interval:\\s+\\[0\\.9293, 0\\.9383\\]")
  expect_manual_output_match(res, "Crude rate =\\s+0\\.0083")
  expect_manual_output_match(res, "Adjusted rate =\\s+0\\.0088")
  expect_manual_output_match(res, "95% conf\\. interval:\\s+\\[0\\.0088, 0\\.0089\\]")
  expect_manual_output_match(res, "-> state = Maine")
  expect_manual_output_match(res, "Total:\\s+992,000\\s+10,515\\.67")
  expect_manual_output_match(res, "Observed cases =\\s+11,051")
  expect_manual_output_match(res, "SMR \\(Obs/Exp\\) =\\s+1\\.05")
  expect_manual_output_match(res, "SMR exact 95% conf\\. interval:\\s+\\[1\\.0314, 1\\.0707\\]")
  expect_manual_output_match(res, "Crude rate =\\s+0\\.0111")
  expect_manual_output_match(res, "Adjusted rate =\\s+0\\.0099")
  expect_manual_output_match(res, "95% conf\\. interval:\\s+\\[0\\.0097, 0\\.0101\\]")
  expect_manual_output_match(res, "Summary of study populations, reporting rates")
  expect_manual_output_match(res, "California\\s+166,285\\s+0\\.008334\\s+0\\.008824\\s+0\\.008782\\s+0\\.008866")
  expect_manual_output_match(res, "Maine\\s+11,051\\s+0\\.011140\\s+0\\.009931\\s+0\\.009747\\s+0\\.010118")
  expect_manual_output_match(res, "Summary of study populations, reporting SMRs")
  expect_manual_output_match(res, "California\\s+166,285\\s+178,078\\.73\\s+0\\.934\\s+0\\.929290\\s+0\\.938271")
  expect_manual_output_match(res, "Maine\\s+11,051\\s+10,515\\.67\\s+1\\.051\\s+1\\.031405\\s+1\\.070688")
})

test_that("dstdize: istdize stored r() results and rate() option", {
  res <- run_manual_example(
    c(
      'use "kahn.dta", clear',
      "quietly istdize death pop age using popkahn, by(state) pop(deaths pop)",
      'display "R_K=" r(k)',
      'display "R_BY=" r(by)',
      'display "OBS1=" el(r(cases_obs),1,1)',
      'display "OBS2=" el(r(cases_obs),1,2)',
      'display "EXP1=" %12.2f el(r(cases_exp),1,1)',
      'display "EXP2=" %12.2f el(r(cases_exp),1,2)',
      'display "SMR1=" %10.6f el(r(smr),1,1)',
      'display "SMR2=" %10.6f el(r(smr),1,2)',
      'display "LB_SMR1=" %10.6f el(r(lb_smr),1,1)',
      'display "UB_SMR1=" %10.6f el(r(ub_smr),1,1)',
      'display "LB_SMR2=" %10.6f el(r(lb_smr),1,2)',
      'display "UB_SMR2=" %10.6f el(r(ub_smr),1,2)',
      'display "ADJ1=" %10.6f el(r(adj),1,1)',
      'display "ADJ2=" %10.6f el(r(adj),1,2)',
      'display "LB_ADJ1=" %10.6f el(r(lb_adj),1,1)',
      'display "UB_ADJ1=" %10.6f el(r(ub_adj),1,1)',
      'display "LB_ADJ2=" %10.6f el(r(lb_adj),1,2)',
      'display "UB_ADJ2=" %10.6f el(r(ub_adj),1,2)',
      "istdize death pop age using popkahn, by(state) rate(rate 0.00945)"
    ),
    data = c("popkahn", "kahn")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_K"), 2)
  expect_identical(manual_tag(res, "R_BY"), "state")
  expect_equal(manual_num(res, "OBS1"), 166285)
  expect_equal(manual_num(res, "OBS2"), 11051)
  expect_equal(manual_num(res, "EXP1"), 178078.73, tolerance = 0.01)
  expect_equal(manual_num(res, "EXP2"), 10515.67, tolerance = 0.01)
  expect_equal(manual_num(res, "SMR1"), 0.934, tolerance = 1e-3)
  expect_equal(manual_num(res, "SMR2"), 1.051, tolerance = 1e-3)
  expect_equal(manual_num(res, "LB_SMR1"), 0.929290, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB_SMR1"), 0.938271, tolerance = 1e-6)
  expect_equal(manual_num(res, "LB_SMR2"), 1.031405, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB_SMR2"), 1.070688, tolerance = 1e-6)
  expect_equal(manual_num(res, "ADJ1"), 0.008824, tolerance = 1e-6)
  expect_equal(manual_num(res, "ADJ2"), 0.009931, tolerance = 1e-6)
  expect_equal(manual_num(res, "LB_ADJ1"), 0.008782, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB_ADJ1"), 0.008866, tolerance = 1e-6)
  expect_equal(manual_num(res, "LB_ADJ2"), 0.009747, tolerance = 1e-6)
  expect_equal(manual_num(res, "UB_ADJ2"), 0.010118, tolerance = 1e-6)
  expect_manual_output_match(res, "Summary of study populations, reporting SMRs")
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
