# Stata 19 Base Reference Manual — reri
# https://www.stata.com/manuals/rreri.pdf
#
#   use "nitrates.dta"
#   describe
#   reri binreg tube drug nitrate
#   reri binreg tube drug nitrate, rr noisily
#   binreg tube drug##nitrate, rr

test_that("reri: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nitrates.dta\"",
      "describe",
      "reri binreg tube drug nitrate",
      "reri binreg tube drug nitrate, rr noisily",
      "binreg tube drug##nitrate, rr"
    )
    , data = c("nitrates")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "RERI\\s+\\.4222523\\s+\\.453286\\s+0\\.93\\s+0\\.352\\s+-\\.466172\\s+1\\.310677")
  expect_manual_output_match(res, "is\\s+0\\.422,\\s+the\\s+difference\\s+between\\s+0\\.777\\s+and\\s+0\\.355\\.")
  expect_manual_output_match(res, "Generalized\\s+linear\\s+models\\s+Number\\s+of\\s+obs\\s+=\\s+1,284")
  expect_manual_output_match(res, "_cons\\s+\\.157969\\s+\\.013697\\s+-21\\.28\\s+0\\.000\\s+\\.1332805\\s+\\.1872307")
})

test_that("reri: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nitrates")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1367L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

