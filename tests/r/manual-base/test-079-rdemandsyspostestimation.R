# Stata 19 Base Reference Manual — demandsys postestimation
# https://www.stata.com/manuals/rdemandsyspostestimation.pdf
#
# Covers Remarks and examples:
#   - Example 1: QUAIDS expenditure elasticities (if n_kids == 2), generate(),
#     atmeans, counterfactual replace n_kids = 2, and technical note on at().
#   - Example 2: GQUAIDS with piconstant(3), estat parameters, return list,
#     minimum quantities minq_1..minq_5, and subsistence expenditure sub_exp.
#   - Example 3: Compensating variation (CV) after gquaids using predict, iuf
#     and predict, ef utilities() prices().
#   - Example 4: Equivalent variation (EV) after gquaids using estimates restore,
#     predict, iuf prices(), and predict, ef utilities().

test_that("demandsys postestimation: manual example 1 average expenditure elasticities", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "estat elasticities if n_kids == 2, expenditure"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*751")
  expect_manual_output_match(res, "Dairy\\s+\\.9028921\\s+\\.0240869\\s+37\\.48\\s+0\\.000\\s+\\.8556826\\s+\\.9501016")
  expect_manual_output_match(res, "Meats\\s+1\\.087763\\s+\\.0156852\\s+69\\.35\\s+0\\.000\\s+1\\.05702\\s+1\\.118505")
  expect_manual_output_match(res, "FruitVeg\\s+\\.9978958\\s+\\.0215996\\s+46\\.20\\s+0\\.000\\s+\\.9555614\\s+1\\.04023")
  expect_manual_output_match(res, "Flours\\s+\\.8523383\\s+\\.0220511\\s+38\\.65\\s+0\\.000\\s+\\.8091189\\s+\\.8955576")
  expect_manual_output_match(res, "Misc\\s+\\.9971274\\s+\\.0265993\\s+37\\.49\\s+0\\.000\\s+\\.9449938\\s+1\\.049261")
})

test_that("demandsys postestimation: manual example 1 generate() option", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "quietly estat elasticities if n_kids == 2, expenditure generate(ee)",
      "summarize ee*"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Approx (<=3e-6): last-digit float rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*ee_1\\s+", c(751, 0.9028921, 0.0753773, 0.5095888, 1.44884), tol = c(0, 1e-6, 1e-6, 1e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*ee_2\\s+", c(751, 1.087763, 0.0664746, 0.8448506, 1.525114), tol = c(0, 1e-6, 1e-6, 1e-6, 2e-6))
  expect_manual_row_approx(res, "^\\s*ee_3\\s+", c(751, 0.9978958, 0.1755427, 0.7566877, 5.07766), tol = c(0, 1e-6, 1e-6, 1e-6, 4e-6))
  expect_manual_output_match(res, "ee_4\\s+751\\s+\\.8523383\\s+\\.1053903\\s+\\.3864381\\s+1\\.110392")
  expect_manual_output_match(res, "ee_5\\s+751\\s+\\.9971274\\s+\\.082875\\s+\\.3257591\\s+1\\.296199")
})

test_that("demandsys postestimation: manual example 1 atmeans option", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "estat elasticities if n_kids == 2, expenditure atmeans"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*751")
  expect_manual_output_match(res, "Dairy\\s+\\.9155493\\s+\\.0232877\\s+39\\.31\\s+0\\.000\\s+\\.8699063\\s+\\.9611923")
  expect_manual_output_match(res, "Meats\\s+1\\.078329\\s+\\.0149179\\s+72\\.28\\s+0\\.000\\s+1\\.04909\\s+1\\.107567")
  expect_manual_output_match(res, "FruitVeg\\s+\\.9804481\\s+\\.0201581\\s+48\\.64\\s+0\\.000\\s+\\.9409389\\s+1\\.019957")
  # Approx (1e-6): last-digit CI rounding vs Stata 19 PDF (.9113205 vs .9113206).
  expect_manual_row_approx(res, "^\\s*Flours\\s+", c(0.8695964, 0.0212882, 40.85, 0.000, 0.8278722, 0.9113206), tol = 1e-6)
  expect_manual_output_match(res, "Misc\\s+1\\.004098\\s+\\.0246939\\s+40\\.66\\s+0\\.000\\s+\\.9556994\\s+1\\.052498")
  expect_manual_output_match(res, "Note:\\s+Elasticities are calculated at prices., demographic variables., and")
  expect_manual_output_match(res, "expenditure means\\.")
})

test_that("demandsys postestimation: manual example 1 counterfactual all households with two children", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "generate n_kids_backup = n_kids",
      "replace n_kids = 2",
      "estat elasticities, expenditure",
      "replace n_kids = n_kids_backup"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(3,409 real changes made\\)")
  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Dairy\\s+\\.8464408\\s+\\.0266003\\s+31\\.82\\s+0\\.000\\s+\\.7943051\\s+\\.8985764")
  # Approx (1e-6): last-digit rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*Meats\\s+", c(1.20188, 0.0252998, 47.51, 0.000, 1.152294, 1.251467), tol = 2e-6)
  expect_manual_output_match(res, "FruitVeg\\s+1\\.130297\\s+\\.0323216\\s+34\\.97\\s+0\\.000\\s+1\\.066948\\s+1\\.193646")
  expect_manual_output_match(res, "Flours\\s+\\.7604338\\s+\\.0229378\\s+33\\.15\\s+0\\.000\\s+\\.7154766\\s+\\.8053911")
  expect_manual_row_approx(res, "^\\s*Misc\\s+", c(0.9082414, 0.0287833, 31.55, 0.000, 0.8518271, 0.9646556), tol = 2e-6)
})

test_that("demandsys postestimation: manual example 1 technical note at(n_kids=2) returns r(459)", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "capture noisily estat elasticities, expenditure at(n_kids=2)",
      'display "AT_RC=" _rc'
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Option at\\(\\) specified; using margins\\.")
  expect_manual_output_match(res, "could not calculate numerical derivatives -- discontinuous region with missing")
  expect_manual_output_match(res, "values encountered")
  expect_identical(manual_tag(res, "AT_RC"), "459", info = res$output)
})

test_that("demandsys postestimation: manual example 2 estat parameters and minimum quantities", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "demandsys gquaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults) piconstant(3) expenditure(expfd) nolog",
      "estat parameters",
      "return list",
      "matrix mu = r(mu)",
      "matrix Nu = r(Nu)",
      "forvalues g = 1/5 {",
      "    generate minq_`g' = mu[`g', 1] + Nu[`g',1]*n_kids + Nu[`g',2]*n_adults",
      "}",
      "generate sub_exp = p_dairy*minq_1 + p_proteins*minq_2 + p_fruitveg*minq_3 + p_flour*minq_4 + p_misc*minq_5",
      "summarize minq_*",
      "summarize sub_exp"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, 'r\\(cmdline\\)\\s*:\\s*"estat parameters"')
  expect_manual_output_match(res, 'r\\(names\\)\\s*:\\s*"alpha beta Gamma lambda mu Nu"')
  expect_manual_output_match(res, "r\\(Nu\\)\\s*:\\s*5\\s*x\\s*2")
  expect_manual_output_match(res, "r\\(mu\\)\\s*:\\s*5\\s*x\\s*1")
  expect_manual_output_match(res, "r\\(lambda\\)\\s*:\\s*5\\s*x\\s*1")
  expect_manual_output_match(res, "r\\(Gamma\\)\\s*:\\s*5\\s*x\\s*5")
  expect_manual_output_match(res, "r\\(beta\\)\\s*:\\s*5\\s*x\\s*1")
  expect_manual_output_match(res, "r\\(alpha\\)\\s*:\\s*5\\s*x\\s*1")

  expect_manual_output_match(res, "minq_1\\s+4,160\\s+-1\\.604524\\s+\\.9955552\\s+-7\\.287278\\s+-\\.2078816")
  expect_manual_output_match(res, "minq_2\\s+4,160\\s+-2\\.893994\\s+1\\.743902\\s+-13\\.71866\\s+-\\.6731574")
  expect_manual_output_match(res, "minq_3\\s+4,160\\s+-5\\.344705\\s+3\\.802853\\s+-29\\.30052\\s+-\\.5518766")
  expect_manual_output_match(res, "minq_4\\s+4,160\\s+\\.3094948\\s+\\.1354879\\s+-\\.0171551\\s+1\\.328884")
  expect_manual_output_match(res, "minq_5\\s+4,160\\s+-\\.1878337\\s+\\.2030023\\s+-1\\.346311\\s+\\.0894622")
  expect_manual_output_match(res, "sub_exp\\s+4,160\\s+-8\\.101177\\s+5\\.480523\\s+-43\\.8327\\s+\\.2678587")
})

test_that("demandsys postestimation: manual examples 3 and 4 compensating and equivalent variation", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys gquaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) nolog",
      "estimates store gquaids",
      "predict u0, iuf",
      "generate ptax_dairy = p_dairy * 1.10",
      "predict ep1u0, ef utilities(u0) prices(ptax_dairy p_proteins p_fruitveg p_flours p_misc)",
      "generate cv = expfd - ep1u0",
      "mean cv, over(n_kids)",
      "estimates restore gquaids",
      "predict u1, iuf prices(ptax_dairy p_proteins p_fruitveg p_flours p_misc)",
      "predict ep0u1, ef utilities(u1)",
      "generate ev = ep0u1 - expfd",
      "mean ev, over(n_kids)"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 3: compensating variation (CV)
  expect_manual_output_match(res, "c\\.cv@n_kids")
  expect_manual_output_match(res, "\\b0\\s+-\\.5142129\\s+\\.0066562\\s+-\\.5272627\\s+-\\.5011632")
  expect_manual_output_match(res, "\\b1\\s+-\\.7762653\\s+\\.013486\\s+-\\.8027049\\s+-\\.7498256")
  expect_manual_output_match(res, "\\b2\\s+-\\.906099\\s+\\.014986\\s+-\\.9354796\\s+-\\.8767183")
  expect_manual_output_match(res, "\\b3\\s+-1\\.067159\\s+\\.0268302\\s+-1\\.11976\\s+-1\\.014557")
  expect_manual_output_match(res, "\\b4\\s+-1\\.222379\\s+\\.0506473\\s+-1\\.321675\\s+-1\\.123084")
  expect_manual_output_match(res, "\\b5\\s+-1\\.550713\\s+\\.1581971\\s+-1\\.860864\\s+-1\\.240562")
  expect_manual_output_match(res, "\\b6\\s+-1\\.304842\\s+\\.2223386\\s+-1\\.740745\\s+-\\.8689394")
  expect_manual_output_match(res, "\\b7\\s+-1\\.902751\\s+\\.1828133\\s+-2\\.261162\\s+-1\\.544339")
  expect_manual_output_match(res, "\\b8\\s+-2\\.923615\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "\\b10\\s+-1\\.743889\\s+\\.\\s+\\.\\s+\\.")

  # Example 4: equivalent variation (EV)
  expect_manual_output_match(res, "\\(results gquaids are active now\\)")
  expect_manual_output_match(res, "c\\.ev@n_kids")
  expect_manual_output_match(res, "\\b0\\s+-\\.5073723\\s+\\.0065622\\s+-\\.5202378\\s+-\\.4945068")
  expect_manual_output_match(res, "\\b1\\s+-\\.7660212\\s+\\.013292\\s+-\\.7920806\\s+-\\.7399619")
  expect_manual_output_match(res, "\\b2\\s+-\\.8940227\\s+\\.014762\\s+-\\.9229642\\s+-\\.8650813")
  expect_manual_output_match(res, "\\b3\\s+-1\\.052523\\s+\\.0264206\\s+-1\\.104322\\s+-1\\.000725")
  expect_manual_output_match(res, "\\b4\\s+-1\\.205508\\s+\\.0498827\\s+-1\\.303304\\s+-1\\.107711")
  expect_manual_output_match(res, "\\b5\\s+-1\\.528723\\s+\\.1554491\\s+-1\\.833486\\s+-1\\.22396")
  expect_manual_output_match(res, "\\b6\\s+-1\\.285957\\s+\\.2186523\\s+-1\\.714633\\s+-\\.8572819")
  expect_manual_output_match(res, "\\b7\\s+-1\\.871658\\s+\\.1780595\\s+-2\\.22075\\s+-1\\.522567")
  expect_manual_output_match(res, "\\b8\\s+-2\\.877365\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "\\b10\\s+-1\\.716629\\s+\\.\\s+\\.\\s+\\.")
})

test_that("demandsys postestimation: R oracle validates the two-child sample and manual elasticities", {
  d <- haven::read_dta(manual_data_path("food_consumption"))
  shares <- as.matrix(as.data.frame(d[, c(
    "w_dairy", "w_proteins", "w_fruitveg", "w_flours", "w_misc"
  )]))
  idx <- as.integer(d$n_kids) == 2
  expect_equal(sum(idx), 751)
  expect_true(all(abs(rowSums(shares) - 1) < 1e-6))

  manual_shares <- colMeans(shares[idx, ])
  manual_elasticities <- c(0.9028921, 1.087763, 0.9978958, 0.8523383, 0.9971274)
  # The expenditure-share-weighted average elasticity must equal one.
  expect_equal(sum(manual_shares * manual_elasticities), 1, tolerance = 5e-3)
})
