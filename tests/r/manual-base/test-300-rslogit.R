# Stata 19 Base Reference Manual — slogit
# https://www.stata.com/manuals/rslogit.pdf
#
#   use "auto2yr.dta", clear
#   tabulate repair
#   slogit repair foreign mpg price gratio
#   test [phi1_2]_cons = [phi1_1]_cons
#   constraint define 1 [phi1_2]_cons = [phi1_1]_cons
#   slogit repair foreign mpg price gratio, constraint(1) nolog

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
