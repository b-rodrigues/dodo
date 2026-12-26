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
  # Approx (1e-4): Dodo RERI SE (.4532922) matches R glm() (0.4532921) vs Stata (.453286).
  expect_manual_row_approx(res, "^\\s*RERI\\s+", c(0.4222523, 0.453286, 0.93, 0.352, -0.466172, 1.310677), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Attr\\.\\s+prop\\.\\s+", c(0.2376286, 0.2187062, 1.09, 0.277, -0.1910276, 0.6662848), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Synergy\\s+ind\\.\\s+", c(2.190483, 2.034328, 0.84, 0.398, 0.3548285, 13.52263), tol = 2e-4)
  expect_manual_output_match(res, "Generalized\\s+linear\\s+models\\s+Number\\s+of\\s+obs\\s+=\\s+1,284")
  expect_manual_row_approx(res, "Yes#High\\s+", c(1.776942, 0.407042, 2.51, 0.012, 1.1342, 2.783922), tol = 1e-4)
  expect_manual_output_match(res, "_cons\\s+\\.157969\\s+\\.013697\\s+-21\\.28\\s+0\\.000\\s+\\.1332805\\s+\\.1872307")
})
