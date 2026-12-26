# Stata 19 Data Management Reference Manual — webuse
# https://www.stata.com/manuals/dwebuse.pdf
#
# Typical use:
#   webuse lifeexp
#   (Life expectancy, 1998)
#   notes
#
# Redirecting the source:
#   webuse set http://www.zzz.edu/users/~sue
#   webuse set http://www.zzz.edu/users/~sue/
#   webuse set www.zzz.edu/users/~sue
#   webuse set

test_that("dwebuse: manual example loads lifeexp and displays its notes", {
  res <- run_manual_example(c(
    "webuse lifeexp",
    "notes",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Life expectancy, 1998\\)")
  expect_manual_output_match(res, "_dta:")
  expect_manual_output_match(res, "lexp")
  expect_manual_output_match(res, "gnppc")
})

test_that("dwebuse: manual example redirects and resets the source URL", {
  res <- run_manual_example(c(
    "webuse set http://www.zzz.edu/users/~sue",
    "webuse set http://www.zzz.edu/users/~sue/",
    "webuse set www.zzz.edu/users/~sue",
    "webuse set",
    "webuse lifeexp",
    "display \"OK\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "OK")
  expect_manual_output_match(res, "\\(Life expectancy, 1998\\)")
})

test_that("dwebuse: R oracle validates the lifeexp dataset fixture", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lifeexp")))
  expect_gt(nrow(d), 0L)
  expect_true(all(c("lexp", "gnppc", "region") %in% names(d)))
})
