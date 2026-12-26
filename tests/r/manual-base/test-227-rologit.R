# Stata 19 Base Reference Manual — ologit
# https://www.stata.com/manuals/rologit.pdf
#
# Example 1:
#   use "fullauto.dta"
#   tabulate rep77 foreign, chi2
#   ologit rep77 foreign
#
# Example 2:
#   ologit rep77 foreign length mpg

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
  expect_manual_output_match(res, "Poor\\s+2\\s+1\\s+3")
  expect_manual_output_match(res, "Fair\\s+10\\s+1\\s+11")
  expect_manual_output_match(res, "Average\\s+20\\s+7\\s+27")
  expect_manual_output_match(res, "Good\\s+13\\s+7\\s+20")
  expect_manual_output_match(res, "Excellent\\s+0\\s+5\\s+5")
  expect_manual_output_match(res, "Total\\s+45\\s+21\\s+66")
  expect_manual_output_match(res, "Pearson chi2\\(4\\)\\s*=\\s*13\\.8619\\s+Pr\\s*=\\s*0\\.008")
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

test_that("ologit: manual example 2 multiple predictors", {
  res <- run_manual_example(
    c(
      'use "fullauto.dta", clear',
      "ologit rep77 foreign length mpg"
    ),
    data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ordered logistic regression\\s+Number of obs\\s*=\\s*66")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s*=\\s*23\\.29")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-78\\.250719\\s+Pseudo R2\\s*=\\s*0\\.1295")
  expect_manual_output_match(res, "foreign\\s+2\\.896807\\s+\\.7906411\\s+3\\.66\\s+0\\.000\\s+1\\.347179\\s+4\\.446435")
  expect_manual_output_match(res, "length\\s+\\.0828275\\s+\\.02272\\s+3\\.65\\s+0\\.000\\s+\\.0382972\\s+\\.1273579")
  expect_manual_output_match(res, "mpg\\s+\\.2307677\\s+\\.0704548\\s+3\\.28\\s+0\\.001\\s+\\.0926788\\s+\\.3688566")
  expect_manual_output_match(res, "/cut1\\s+17\\.92748\\s+5\\.551191\\s+7\\.047344\\s+28\\.80761")
  expect_manual_output_match(res, "/cut2\\s+19\\.86506\\s+5\\.59648\\s+8\\.896161\\s+30\\.83396")
  expect_manual_output_match(res, "/cut3\\s+22\\.10331\\s+5\\.708936\\s+10\\.914\\s+33\\.29262")
  expect_manual_output_match(res, "/cut4\\s+24\\.69213\\s+5\\.890754\\s+13\\.14647\\s+36\\.2378")
})

