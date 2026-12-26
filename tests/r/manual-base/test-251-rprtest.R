# Stata 19 Base Reference Manual — prtest
# https://www.stata.com/manuals/rprtest.pdf

test_that("prtest Ex 1: one-sample test of proportion", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "prtest foreign == 0.4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+proportion\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "Variable\\s+Mean\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "foreign\\s+\\.2972973\\s+\\.0531331\\s+\\.1931583\\s+\\.4014363")
  expect_manual_output_match(res, "p\\s*=\\s*proportion\\(foreign\\)\\s+z\\s*=\\s*-1\\.8034")
  expect_manual_output_match(res, "H0:\\s*p\\s*=\\s*0\\.4")
  expect_manual_output_match(res, "Ha:\\s*p\\s*<\\s*0\\.4\\s+Ha:\\s*p\\s*!=\\s*0\\.4\\s+Ha:\\s*p\\s*>\\s*0\\.4")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0357")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0713")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9643")
})

test_that("prtest Ex 2: two-sample test of proportions using variables", {
  res <- run_manual_example(
    c(
      'use "cure.dta", clear',
      "prtest cure1 == cure2"
    ),
    data = c("cure")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+test\\s+of\\s+proportions\\s+cure1:\\s+Number\\s+of\\s+obs\\s+=\\s+50")
  expect_manual_output_match(res, "cure2:\\s+Number\\s+of\\s+obs\\s+=\\s+59")
  expect_manual_output_match(res, "Variable\\s+Mean\\s+Std\\.\\s+err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "cure1\\s+\\.52\\s+\\.0706541\\s+\\.3815205\\s+\\.6584795")
  expect_manual_output_match(res, "cure2\\s+\\.7118644\\s+\\.0589618\\s+\\.5963013\\s+\\.8274275")
  expect_manual_output_match(res, "diff\\s+-\\.1918644\\s+\\.0920245\\s+-\\.372229\\s+-\\.0114998")
  expect_manual_output_match(res, "under\\s+H0:\\s+\\.0931155\\s+-2\\.06\\s+0\\.039")
  expect_manual_output_match(res, "diff\\s*=\\s*prop\\(cure1\\)\\s*-\\s*prop\\(cure2\\)\\s+z\\s*=\\s*-2\\.0605")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Ha:\\s*diff\\s*<\\s*0\\s+Ha:\\s*diff\\s*!=\\s*0\\s+Ha:\\s*diff\\s*>\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0197")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0394")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9803")
})

test_that("prtest Ex 3: one-sample test of proportion, adjusting for clusters", {
  res <- run_manual_example(
    c(
      'use "infection.dta", clear',
      "prtest infect == 0.6, cluster(subject) rho(0.2)"
    ),
    data = c("infection")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+proportion\\s+Number\\s+of\\s+obs\\s+=\\s+142")
  expect_manual_output_match(res, "Cluster\\s+variable:\\s+subject\\s+Number\\s+of\\s+clusters\\s+=\\s+29")
  expect_manual_output_match(res, "Avg\\.\\s+cluster\\s+size\\s+=\\s+4\\.90")
  expect_manual_output_match(res, "CV\\s+cluster\\s+size\\s+=\\s+0\\.2419")
  expect_manual_output_match(res, "Intraclass\\s+corr\\.\\s+=\\s+0\\.2000")
  expect_manual_output_match(res, "infection\\s+\\.6619718\\s+\\.0537974\\s+\\.5565308\\s+\\.7674129")
  expect_manual_output_match(res, "p\\s*=\\s*proportion\\(infection\\)\\s+z\\s*=\\s*1\\.1123")
  expect_manual_output_match(res, "H0:\\s*p\\s*=\\s*0\\.6")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.8670")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.2660")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.1330")
})

test_that("prtest Ex 4: two-sample test of proportions using groups, adjusting for clusters", {
  res <- run_manual_example(
    c(
      'use "pneumoniacrt.dta", clear',
      "prtest pneumonia, by(vaccine) cluster(cluster) rho(0.02)"
    ),
    data = c("pneumoniacrt")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+test\\s+of\\s+proportions")
  expect_manual_output_match(res, "Cluster\\s+variable:\\s+cluster")
  expect_manual_output_match(res, "Group:\\s+MnCC\\s+Group:\\s+PnCRM7")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+238\\s+Number\\s+of\\s+obs\\s+=\\s+211")
  expect_manual_output_match(res, "Number\\s+of\\s+clusters\\s+=\\s+18\\s+Number\\s+of\\s+clusters\\s+=\\s+18")
  expect_manual_output_match(res, "Avg\\.\\s+cluster\\s+size\\s+=\\s+13\\.22\\s+Avg\\.\\s+cluster\\s+size\\s+=\\s+11\\.72")
  expect_manual_output_match(res, "CV\\s+cluster\\s+size\\s+=\\s+0\\.9605\\s+CV\\s+cluster\\s+size\\s+=\\s+0\\.7976")
  expect_manual_output_match(res, "Intraclass\\s+corr\\.\\s+=\\s+0\\.0200\\s+Intraclass\\s+corr\\.\\s+=\\s+0\\.0200")
  expect_manual_output_match(res, "MnCC\\s+\\.2226891\\s+\\.0329017\\s+\\.1582029\\s+\\.2871753")
  expect_manual_output_match(res, "PnCRM7\\s+\\.1658768\\s+\\.0299027\\s+\\.1072686\\s+\\.224485")
  expect_manual_output_match(res, "diff\\s+\\.0568123\\s+\\.04446\\s+-\\.0303278\\s+\\.1439524")
  expect_manual_output_match(res, "under\\s+H0:\\s+\\.0447641\\s+1\\.27\\s+0\\.204")
  expect_manual_output_match(res, "diff\\s*=\\s*prop\\(MnCC\\)\\s*-\\s*prop\\(PnCRM7\\)\\s+z\\s*=\\s*1\\.2691")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.8978")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.2044")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.1022")
})

test_that("prtest Ex 5: prtesti one-sample immediate form", {
  res <- run_manual_example(
    c(
      "prtesti 50 0.52 0.70"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+proportion\\s+x:\\s+Number\\s+of\\s+obs\\s+=\\s+50")
  expect_manual_output_match(res, "Mean\\s+Std\\.\\s+err\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "x\\s+\\.52\\s+\\.0706541\\s+\\.3815205\\s+\\.6584795")
  expect_manual_output_match(res, "p\\s*=\\s*proportion\\(x\\)\\s+z\\s*=\\s*-2\\.7775")
  expect_manual_output_match(res, "H0:\\s*p\\s*=\\s*0\\.7")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0027")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0055")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9973")
})

test_that("prtest Ex 6: prtesti two-sample immediate form", {
  res <- run_manual_example(
    c(
      "prtesti 30 0.4 45 0.67"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+test\\s+of\\s+proportions\\s+x:\\s+Number\\s+of\\s+obs\\s+=\\s+30")
  expect_manual_output_match(res, "y:\\s+Number\\s+of\\s+obs\\s+=\\s+45")
  expect_manual_output_match(res, "Mean\\s+Std\\.\\s+err\\.\\s+z\\s+P>\\|z\\|\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "x\\s+\\.4\\s+\\.0894427\\s+\\.2246955\\s+\\.5753045")
  expect_manual_output_match(res, "y\\s+\\.67\\s+\\.0700952\\s+\\.532616\\s+\\.807384")
  expect_manual_output_match(res, "diff\\s+-\\.27\\s+\\.1136368\\s+-\\.4927241\\s+-\\.0472759")
  expect_manual_output_match(res, "under\\s+H0:\\s+\\.1169416\\s+-2\\.31\\s+0\\.021")
  expect_manual_output_match(res, "diff\\s*=\\s*prop\\(x\\)\\s*-\\s*prop\\(y\\)\\s+z\\s*=\\s*-2\\.3088")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0105")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0210")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9895")
})
