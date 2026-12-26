# Stata 19 Base Reference Manual — reri
# https://www.stata.com/manuals/rreri.pdf
#
#   use "nitrates.dta", clear
#   describe
#   reri binreg tube drug nitrate
#   reri binreg tube drug nitrate, rr noisily
#   binreg tube drug##nitrate, rr

test_that("reri: manual example output", {
  res <- run_manual_example(
    c(
      'use "nitrates.dta", clear',
      "describe",
      "reri binreg tube drug nitrate",
      "reri binreg tube drug nitrate, rr noisily",
      "binreg tube drug##nitrate, rr"
    ),
    data = c("nitrates")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "RERI\\s+\\.4222523\\s+\\.453286\\s+0\\.93\\s+0\\.352\\s+-\\.466172\\s+1\\.310677")
  expect_manual_output_match(res, "Attr\\.\\s+prop\\.\\s+\\.2376286\\s+\\.2187062\\s+1\\.09\\s+0\\.277\\s+-\\.1910276\\s+\\.6662848")
  expect_manual_output_match(res, "Synergy\\s+ind\\.\\s+2\\.190483\\s+2\\.034328\\s+0\\.84\\s+0\\.398\\s+\\.3548285\\s+13\\.52263")
  expect_manual_output_match(res, "Generalized\\s+linear\\s+models\\s+Number\\s+of\\s+obs\\s+=\\s+1,284")
  expect_manual_output_match(res, "Yes#High\\s+1\\.776942\\s+\\.407042\\s+2\\.51\\s+0\\.012\\s+1\\.1342\\s+2\\.783922")
  expect_manual_output_match(res, "_cons\\s+\\.157969\\s+\\.013697\\s+-21\\.28\\s+0\\.000\\s+\\.1332805\\s+\\.1872307")
})
