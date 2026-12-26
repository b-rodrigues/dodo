# Stata 19 Base Reference Manual — ologit
# https://www.stata.com/manuals/rologit.pdf
#
#   use "fullauto.dta"
#   tabulate rep77 foreign, chi2
#   ologit rep77 foreign

test_that("ologit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "tabulate rep77 foreign, chi2",
      "ologit rep77 foreign"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ordered logistic regression\\s+Number of obs\\s*=\\s*66")
  expect_manual_output_match(res, "LR chi2\\(1\\)\\s*=\\s*7\\.97")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0047")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-85\\.908161\\s+Pseudo R2\\s*=\\s*0\\.0444")
  expect_manual_output_match(res, "foreign\\s+1\\.455878\\s+\\.5308951\\s+2\\.74\\s+0\\.006\\s+\\.4153425\\s+2\\.496413")
  expect_manual_output_match(res, "/cut1\\s+-2\\.765562\\s+\\.5988208\\s+-3\\.939229\\s+-1\\.591895")
  expect_manual_output_match(res, "/cut2\\s+-\\.9963603\\s+\\.3217706\\s+-1\\.627019\\s+-\\.3657016")
  expect_manual_output_match(res, "/cut3\\s+\\.9426153\\s+\\.3136398\\s+\\.3278925\\s+1\\.557338")
  expect_manual_output_match(res, "/cut4\\s+3\\.123351\\s+\\.5423257\\s+2\\.060412\\s+4\\.18629")
})

