# Stata 19 Base Reference Manual — ztest
# https://www.stata.com/manuals/rztest.pdf

test_that("ztest Ex 1: one-sample z test", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "ztest mpg==20, sd(6)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+z\\s+test")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\.\\s+err\\.\\s+Std\\.\\s+dev\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6974858\\s+6\\s+19\\.93025\\s+22\\.66434")
  expect_manual_output_match(res, "mean\\s*=\\s*mean\\(mpg\\)\\s+z\\s*=\\s*1\\.8600")
  expect_manual_output_match(res, "H0:\\s*mean\\s*=\\s*20")
  expect_manual_output_match(res, "Ha:\\s*mean\\s*<\\s*20\\s+Ha:\\s*mean\\s*!=\\s*20\\s+Ha:\\s*mean\\s*>\\s*20")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.9686")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0629")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.0314")
})

test_that("ztest Ex 2a: two-sample z test using groups, common sd", {
  res <- run_manual_example(
    c(
      'use "fuel3.dta", clear',
      "ztest mpg, by(treated) sd(3)"
    ),
    data = c("fuel3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+z\\s+test")
  expect_manual_output_match(res, "Group\\s+Obs\\s+Mean\\s+Std\\.\\s+err\\.\\s+Std\\.\\s+dev\\.\\s+\\[95%\\s+conf\\.\\s+interval\\]")
  expect_manual_output_match(res, "0\\s+12\\s+21\\s+\\.8660254\\s+3\\s+19\\.30262\\s+22\\.69738")
  expect_manual_output_match(res, "1\\s+12\\s+22\\.75\\s+\\.8660254\\s+3\\s+21\\.05262\\s+24\\.44738")
  expect_manual_output_match(res, "diff\\s+-1\\.75\\s+1\\.224745\\s+-4\\.150456\\s+\\.6504558")
  expect_manual_output_match(res, "diff\\s*=\\s*mean\\(0\\)\\s*-\\s*mean\\(1\\)\\s+z\\s*=\\s*-1\\.4289")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0765")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.1530")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9235")
})

test_that("ztest Ex 2b: two-sample z test using groups, sd1/sd2", {
  res <- run_manual_example(
    c(
      'use "fuel3.dta", clear',
      "ztest mpg, by(treated) sd1(2.7) sd2(3.2)"
    ),
    data = c("fuel3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+z\\s+test")
  expect_manual_output_match(res, "0\\s+12\\s+21\\s+\\.7794229\\s+2\\.7\\s+19\\.47236\\s+22\\.52764")
  expect_manual_output_match(res, "1\\s+12\\s+22\\.75\\s+\\.9237604\\s+3\\.2\\s+20\\.93946\\s+24\\.56054")
  expect_manual_output_match(res, "diff\\s+-1\\.75\\s+1\\.208649\\s+-4\\.118909\\s+\\.6189093")
  expect_manual_output_match(res, "diff\\s*=\\s*mean\\(0\\)\\s*-\\s*mean\\(1\\)\\s+z\\s*=\\s*-1\\.4479")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0738")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.1476")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9262")
})

test_that("ztest Ex 3: two-sample z test using variables, unpaired", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "ztest mpg1==mpg2, unpaired sd(3)"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+z\\s+test")
  expect_manual_output_match(res, "mpg1\\s+12\\s+21\\s+\\.8660254\\s+3\\s+19\\.30262\\s+22\\.69738")
  expect_manual_output_match(res, "mpg2\\s+12\\s+22\\.75\\s+\\.8660254\\s+3\\s+21\\.05262\\s+24\\.44738")
  expect_manual_output_match(res, "diff\\s+-1\\.75\\s+1\\.224745\\s+-4\\.150456\\s+\\.6504558")
  expect_manual_output_match(res, "diff\\s*=\\s*mean\\(mpg1\\)\\s*-\\s*mean\\(mpg2\\)\\s+z\\s*=\\s*-1\\.4289")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0765")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.1530")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9235")
})

test_that("ztest Ex 4a: paired z test with sd and corr", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "ztest mpg1==mpg2, sd(2) corr(0.4)"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Paired\\s+z\\s+test")
  expect_manual_output_match(res, "mpg1\\s+12\\s+21\\s+\\.5773503\\s+2\\s+19\\.86841\\s+22\\.13159")
  expect_manual_output_match(res, "mpg2\\s+12\\s+22\\.75\\s+\\.5773503\\s+2\\s+21\\.61841\\s+23\\.88159")
  expect_manual_output_match(res, "diff\\s+12\\s+-1\\.75\\s+\\.6324555\\s+2\\.19089\\s+-2\\.98959\\s+-\\.5104099")
  expect_manual_output_match(res, "mean\\(diff\\)\\s*=\\s*mean\\(mpg1\\s*-\\s*mpg2\\)\\s+z\\s*=\\s*-2\\.7670")
  expect_manual_output_match(res, "H0:\\s*mean\\(diff\\)\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0028")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0057")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9972")
})

test_that("ztest Ex 4b: paired z test with sddiff", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "ztest mpg1==mpg2, sddiff(2.191)"
    ),
    data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Paired\\s+z\\s+test")
  expect_manual_output_match(res, "diff\\s+12\\s+-1\\.75\\s+\\.6324872\\s+2\\.191\\s+-2\\.989652\\s+-\\.5103478")
  expect_manual_output_match(res, "mean\\(diff\\)\\s*=\\s*mean\\(mpg1\\s*-\\s*mpg2\\)\\s+z\\s*=\\s*-2\\.7669")
  expect_manual_output_match(res, "H0:\\s*mean\\(diff\\)\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0028")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0057")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9972")
})

test_that("ztest Ex 5: one-sample z test adjusting for clusters", {
  res <- run_manual_example(
    c(
      'use "sat.dta", clear',
      "ztest score == 600, cluster(class) rho(0.7) sd(132)"
    ),
    data = c("sat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+z\\s+test\\s+Number\\s+of\\s+clusters\\s+=\\s+15")
  expect_manual_output_match(res, "Cluster\\s+variable:\\s+class\\s+Cluster\\s+size\\s+=\\s+5")
  expect_manual_output_match(res, "Intraclass\\s+corr\\.\\s+=\\s+0\\.7000")
  expect_manual_output_match(res, "score\\s+75\\s+504\\.8\\s+29\\.71222\\s+132\\s+446\\.5651\\s+563\\.0349")
  expect_manual_output_match(res, "mean\\s*=\\s*mean\\(score\\)\\s+z\\s*=\\s*-3\\.2041")
  expect_manual_output_match(res, "H0:\\s*mean\\s*=\\s*600")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0007")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0014")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9993")
})

test_that("ztest Ex 6: two-sample z test using groups adjusting for clusters", {
  res <- run_manual_example(
    c(
      'use "dcfd_trial.dta", clear',
      "ztest lbmi, by(group) cluster(practice) rho(0.028) sd(0.35)"
    ),
    data = c("dcfd_trial")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+z\\s+test")
  expect_manual_output_match(res, "Cluster\\s+variable:\\s+practice")
  expect_manual_output_match(res, "Group:\\s+Control\\s+Group:\\s+Interv\\.")
  expect_manual_output_match(res, "Number\\s+of\\s+clusters\\s+=\\s+20\\s+Number\\s+of\\s+clusters\\s+=\\s+18")
  expect_manual_output_match(res, "Avg\\.\\s+cluster\\s+size\\s+=\\s+5\\.10\\s+Avg\\.\\s+cluster\\s+size\\s+=\\s+7\\.67")
  expect_manual_output_match(res, "CV\\s+cluster\\s+size\\s+=\\s+0\\.5330\\s+CV\\s+cluster\\s+size\\s+=\\s+0\\.5126")
  expect_manual_output_match(res, "Intraclass\\s+corr\\.\\s+=\\s+0\\.0280\\s+Intraclass\\s+corr\\.\\s+=\\s+0\\.0280")
  expect_manual_output_match(res, "Control\\s+102\\s+2\\.62954\\s+\\.0372502\\s+\\.35\\s+2\\.556531\\s+2\\.702549")
  expect_manual_output_match(res, "Interv\\.\\s+138\\s+2\\.749023\\s+\\.0332182\\s+\\.35\\s+2\\.683916\\s+2\\.81413")
  expect_manual_output_match(res, "diff\\s+-\\.1194831\\s+\\.0499102\\s+-\\.2173054\\s+-\\.0216608")
  expect_manual_output_match(res, "diff\\s*=\\s*mean\\(Control\\)\\s*-\\s*mean\\(Interv\\.\\)\\s+z\\s*=\\s*-2\\.3940")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0083")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0167")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9917")
})

test_that("ztest Ex 7: ztesti one-sample immediate form", {
  res <- run_manual_example(
    c(
      "ztesti 24 62.6 15.8 75"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+z\\s+test")
  expect_manual_output_match(res, "x\\s+24\\s+62\\.6\\s+3\\.225161\\s+15\\.8\\s+56\\.2788\\s+68\\.9212")
  expect_manual_output_match(res, "mean\\s*=\\s*mean\\(x\\)\\s+z\\s*=\\s*-3\\.8448")
  expect_manual_output_match(res, "H0:\\s*mean\\s*=\\s*75")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0001")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0001")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9999")
})

test_that("ztest Ex 8: ztesti two-sample immediate form", {
  res <- run_manual_example(
    c(
      "ztesti 20 20 5 32 15 4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Two-sample\\s+z\\s+test")
  expect_manual_output_match(res, "x\\s+20\\s+20\\s+1\\.118034\\s+5\\s+17\\.80869\\s+22\\.19131")
  expect_manual_output_match(res, "y\\s+32\\s+15\\s+\\.7071068\\s+4\\s+13\\.6141\\s+16\\.3859")
  expect_manual_output_match(res, "diff\\s+5\\s+1\\.322876\\s+2\\.407211\\s+7\\.592789")
  expect_manual_output_match(res, "diff\\s*=\\s*mean\\(x\\)\\s*-\\s*mean\\(y\\)\\s+z\\s*=\\s*3\\.7796")
  expect_manual_output_match(res, "H0:\\s*diff\\s*=\\s*0")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.9999")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0002")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.0001")
})
