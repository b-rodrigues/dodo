# Stata 19 Base Reference Manual — roccomp
# https://www.stata.com/manuals/rroccomp.pdf
#
#   use "ct.dta", clear
#   list in 1/7, sep(0)
#   roccomp status mod1 mod2, graph summary
#   use "ct2.dta", clear
#   roccomp status mod1 mod2 mod3, graph summary
#   roccomp status mod1 mod3
#   matrix C=(1,0,-1)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(1,-.5,-.5)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(-1,0,1 \ 0,-1,1)
#   mat list C

test_that("roccomp: manual example output", {
  res <- run_manual_example(
    c(
      'use "ct.dta", clear',
      "list in 1/7, sep(0)",
      "roccomp status mod1 mod2, graph summary",
      'use "ct2.dta", clear',
      "roccomp status mod1 mod2 mod3, graph summary",
      "roccomp status mod1 mod3",
      "matrix C=(1,0,-1)",
      "roccomp status mod1 mod2 mod3, test(C)",
      "matrix C=(1,-.5,-.5)",
      "roccomp status mod1 mod2 mod3, test(C)",
      "matrix C=(-1,0,1 \\ 0,-1,1)",
      "mat list C"
    ),
    data = c("ct", "ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mod1\\s+112\\s+0\\.8828\\s+0\\.0317\\s+0\\.82067\\s+0\\.94498")
  expect_manual_output_match(res, "mod2\\s+112\\s+0\\.9302\\s+0\\.0256\\s+0\\.88005\\s+0\\.98042")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*2\\.31\\s+Prob>chi2\\s*=\\s*0\\.1282")
  expect_manual_output_match(res, "mod3\\s+112\\s+0\\.9240\\s+0\\.0241\\s+0\\.87670\\s+0\\.97132")
  expect_manual_output_match(res, "chi2\\(2\\)\\s*=\\s*6\\.54\\s+Prob>chi2\\s*=\\s*0\\.0381")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*5\\.25\\s+Prob>chi2\\s*=\\s*0\\.0220")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*3\\.43\\s+Prob>chi2\\s*=\\s*0\\.0642")
  expect_manual_output_match(res, "r1\\s+-1\\s+0\\s+1")
  expect_manual_output_match(res, "r2\\s+0\\s+-1\\s+1")
})
