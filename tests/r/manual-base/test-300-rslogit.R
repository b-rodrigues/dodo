# Stata 19 Base Reference Manual — slogit
# https://www.stata.com/manuals/rslogit.pdf
#
#   use "auto2yr.dta", clear
#   tabulate repair
#   slogit repair foreign mpg price gratio
#   test [phi1_2]_cons = [phi1_1]_cons
#   constraint define 1 [phi1_2]_cons = [phi1_1]_cons
#   slogit repair foreign mpg price gratio, constraint(1) nolog
#   use "sysdsn1.dta", clear
#   slogit insure age male nonwhite i.site, dim(2) base(1)
#   mlogit insure age male nonwhite i.site, nolog
#   slogit insure age male nonwhite i.site, dim(1) base(1) nolog

test_that("slogit: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto2yr.dta", clear',
      "tabulate repair",
      "slogit repair foreign mpg price gratio",
      "test [phi1_2]_cons = [phi1_1]_cons",
      "constraint define 1 [phi1_2]_cons = [phi1_1]_cons",
      "slogit repair foreign mpg price gratio, constraint(1) nolog"
    ),
    data = c("auto2yr")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poor\\s+5\\s+3\\.70\\s+3\\.70")
  expect_manual_output_match(res, "Stereotype\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*135")
  expect_manual_output_match(res, "Wald\\s+chi2\\(4\\)\\s*=\\s*9\\.33")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-159\\.25691")
  expect_manual_output_match(res, "foreign\\s+5\\.947382\\s+2\\.094126\\s+2\\.84\\s+0\\.005")
  expect_manual_output_match(res, "/phi1_2\\s+1\\.262268\\s+\\.3530565\\s+3\\.58\\s+0\\.000")
  expect_manual_output_match(res, "/theta1\\s+-6\\.864749\\s+4\\.21252\\s+-1\\.63\\s+0\\.103")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*0\\.55")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.4576")
  expect_manual_output_match(res, "Wald\\s+chi2\\(4\\)\\s*=\\s*21\\.28")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-159\\.65769")
  expect_manual_output_match(res, "foreign\\s+7\\.166515\\s+1\\.690177\\s+4\\.24\\s+0\\.000")
  expect_manual_output_match(res, "/phi1_3\\s+\\.9751096\\s+\\.1286563\\s+7\\.58\\s+0\\.000")
})

test_that("slogit: manual example 2 dim(2) base(1)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "slogit insure age male nonwhite i.site, dim(2) base(1)"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Stereotype\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*615")
  expect_manual_output_match(res, "Wald\\s+chi2\\(10\\)\\s*=\\s*38\\.17")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-534\\.36165\\s+Prob\\s+>\\s+chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "\\[phi1_2\\]_cons\\s*=\\s*1")
  expect_manual_output_match(res, "\\[phi1_3\\]_cons\\s*=\\s*0")
  expect_manual_output_match(res, "\\[phi2_2\\]_cons\\s*=\\s*0")
  expect_manual_output_match(res, "\\[phi2_3\\]_cons\\s*=\\s*1")
  expect_manual_output_match(res, "^dim1\\s*$")
  expect_manual_output_match(res, "age\\s+\\.011745\\s+\\.0061946\\s+1\\.90\\s+0\\.058\\s+-\\s*\\.0003962\\s+\\.0238862")
  expect_manual_output_match(res, "male\\s+-\\s*\\.5616934\\s+\\.2027465\\s+-2\\.77\\s+0\\.006\\s+-\\s*\\.9590693\\s+-\\s*\\.1643175")
  expect_manual_output_match(res, "nonwhite\\s+-\\s*\\.9747768\\s+\\.2363213\\s+-4\\.12\\s+0\\.000\\s+-1\\.437958\\s+-\\s*\\.5115955")
  expect_manual_output_match(res, "\\b2\\s+-\\s*\\.1130359\\s+\\.2101903\\s+-0\\.54\\s+0\\.591\\s+-\\s*\\.5250013\\s+\\.2989296")
  expect_manual_output_match(res, "\\b3\\s+\\.5879879\\s+\\.2279351\\s+2\\.58\\s+0\\.010\\s+\\.1412433\\s+1\\.034733")
  expect_manual_output_match(res, "^dim2\\s*$")
  expect_manual_output_match(res, "age\\s+\\.0077961\\s+\\.0114418\\s+0\\.68\\s+0\\.496\\s+-\\s*\\.0146294\\s+\\.0302217")
  expect_manual_output_match(res, "male\\s+-\\s*\\.4518496\\s+\\.3674867\\s+-1\\.23\\s+0\\.219\\s+-1\\.17211\\s+\\.268411")
  expect_manual_output_match(res, "nonwhite\\s+-\\s*\\.2170589\\s+\\.4256361\\s+-0\\.51\\s+0\\.610\\s+-1\\.05129\\s+\\.6171725")
  expect_manual_output_match(res, "\\b2\\s+1\\.211563\\s+\\.4705127\\s+2\\.57\\s+0\\.010\\s+\\.2893747\\s+2\\.133751")
  expect_manual_output_match(res, "\\b3\\s+\\.2078123\\s+\\.3662926\\s+0\\.57\\s+0\\.570\\s+-\\s*\\.510108\\s+\\.9257327")
  expect_manual_output_match(res, "/phi1_1\\s+0\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "/phi1_2\\s+1\\s+\\(constrained\\)")
  expect_manual_output_match(res, "/phi1_3\\s+0\\s+\\(omitted\\)")
  expect_manual_output_match(res, "/phi2_1\\s+0\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "/phi2_2\\s+0\\s+\\(omitted\\)")
  expect_manual_output_match(res, "/phi2_3\\s+1\\s+\\(constrained\\)")
  expect_manual_output_match(res, "/theta1\\s+0\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "/theta2\\s+\\.2697127\\s+\\.3284422\\s+0\\.82\\s+0\\.412\\s+-\\s*\\.3740222\\s+\\.9134476")
  expect_manual_output_match(res, "/theta3\\s+-1\\.286943\\s+\\.5923219\\s+-2\\.17\\s+0\\.030\\s+-2\\.447872\\s+-\\s*\\.1260134")
  expect_manual_output_match(res, "\\(insure=Indemnity is the base outcome\\)")
})

test_that("slogit: manual example 2 comparison mlogit", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite i.site, nolog"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*615")
  expect_manual_output_match(res, "LR\\s+chi2\\(10\\)\\s*=\\s*42\\.99")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-534\\.36165\\s+Pseudo\\s+R2\\s*=\\s*0\\.0387")
  expect_manual_output_match(res, "Indemnity\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "age\\s+-\\s*\\.011745\\s+\\.0061946\\s+-1\\.90\\s+0\\.058\\s+-\\s*\\.0238862\\s+\\.0003962")
  expect_manual_output_match(res, "male\\s+\\.5616934\\s+\\.2027465\\s+2\\.77\\s+0\\.006\\s+\\.1643175\\s+\\.9590693")
  expect_manual_output_match(res, "nonwhite\\s+\\.9747768\\s+\\.2363213\\s+4\\.12\\s+0\\.000\\s+\\.5115955\\s+1\\.437958")
  expect_manual_output_match(res, "\\b2\\s+\\.1130359\\s+\\.2101903\\s+0\\.54\\s+0\\.591\\s+-\\s*\\.2989296\\s+\\.5250013")
  expect_manual_output_match(res, "\\b3\\s+-\\s*\\.5879879\\s+\\.2279351\\s+-2\\.58\\s+0\\.010\\s+-1\\.034733\\s+-\\s*\\.1412433")
  expect_manual_output_match(res, "_cons\\s+\\.2697127\\s+\\.3284422\\s+0\\.82\\s+0\\.412\\s+-\\s*\\.3740222\\s+\\.9134476")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0077961\\s+\\.0114418\\s+-0\\.68\\s+0\\.496\\s+-\\s*\\.0302217\\s+\\.0146294")
  expect_manual_output_match(res, "male\\s+\\.4518496\\s+\\.3674867\\s+1\\.23\\s+0\\.219\\s+-\\s*\\.268411\\s+1\\.17211")
  expect_manual_output_match(res, "nonwhite\\s+\\.2170589\\s+\\.4256361\\s+0\\.51\\s+0\\.610\\s+-\\s*\\.6171725\\s+1\\.05129")
  expect_manual_output_match(res, "\\b2\\s+-1\\.211563\\s+\\.4705127\\s+-2\\.57\\s+0\\.010\\s+-2\\.133751\\s+-\\s*\\.2893747")
  expect_manual_output_match(res, "\\b3\\s+-\\s*\\.2078123\\s+\\.3662926\\s+-0\\.57\\s+0\\.570\\s+-\\s*\\.9257327\\s+\\.510108")
  expect_manual_output_match(res, "_cons\\s+-1\\.286943\\s+\\.5923219\\s+-2\\.17\\s+0\\.030\\s+-2\\.447872\\s+-\\s*\\.1260134")
})

test_that("slogit: manual example 2 dim(1) base(1)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "slogit insure age male nonwhite i.site, dim(1) base(1) nolog"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Stereotype\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s*=\\s*615")
  expect_manual_output_match(res, "Wald\\s+chi2\\(5\\)\\s*=\\s*28\\.20")
  expect_manual_output_match(res, "Log\\s+likelihood\\s*=\\s*-539\\.75205\\s+Prob\\s+>\\s+chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "\\[phi1_2\\]_cons\\s*=\\s*1")
  expect_manual_output_match(res, "age\\s+\\.0108366\\s+\\.0061918\\s+1\\.75\\s+0\\.080\\s+-\\s*\\.0012992\\s+\\.0229723")
  expect_manual_output_match(res, "male\\s+-\\s*\\.5032537\\s+\\.2078171\\s+-2\\.42\\s+0\\.015\\s+-\\s*\\.9105678\\s+-\\s*\\.0959396")
  # 1e-7 last-digit rounding (-.948035 vs -.9480351)
  expect_manual_row_approx(res, "^\\s*nonwhite\\s+", c(-0.9480351, 0.2340604, -4.05, 0.000, -1.406785, -0.489285), tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6))
  expect_manual_output_match(res, "\\b2\\s+-\\s*\\.2444316\\s+\\.2246366\\s+-1\\.09\\s+0\\.277\\s+-\\s*\\.6847113\\s+\\.1958481")
  expect_manual_output_match(res, "\\b3\\s+\\.556665\\s+\\.2243799\\s+2\\.48\\s+0\\.013\\s+\\.1168886\\s+\\.9964415")
  expect_manual_output_match(res, "/phi1_1\\s+0\\s+\\(base outcome\\)")
  expect_manual_output_match(res, "/phi1_2\\s+1\\s+\\(constrained\\)")
  expect_manual_output_match(res, "/phi1_3\\s+\\.0383539\\s+\\.4079705\\s+0\\.09\\s+0\\.925\\s+-\\s*\\.7612535\\s+\\.8379613")
  expect_manual_output_match(res, "/theta1\\s+0\\s+\\(base outcome\\)")
  # 1e-7 last-digit rounding (.1875419 vs .187542)
  expect_manual_row_approx(res, "^\\s*/theta2\\s+", c(0.187542, 0.3303847, 0.57, 0.570, -0.4600001, 0.835084), tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-6))
  expect_manual_output_match(res, "/theta3\\s+-1\\.860134\\s+\\.2158898\\s+-8\\.62\\s+0\\.000\\s+-2\\.28327\\s+-1\\.436997")
  expect_manual_output_match(res, "\\(insure=Indemnity is the base outcome\\)")
})
