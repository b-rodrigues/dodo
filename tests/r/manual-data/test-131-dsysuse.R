# Stata 19 Data Management Reference Manual — sysuse
# https://www.stata.com/manuals/dsysuse.pdf
#
# Typical use:
#   sysuse dir
#   use lifeexp          (fails: file lifeexp.dta not found, r(601))
#   sysuse lifeexp
#   notes

test_that("dsysuse: manual example lists shipped datasets and rejects bare use", {
  res <- run_manual_example(c(
    "sysuse dir",
    "capture use lifeexp",
    "display \"RC=\" _rc"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "lifeexp")
  expect_manual_output_match(res, "file lifeexp\\.dta not found")
  expect_manual_output_match(res, "r\\(601\\)")
  expect_identical(manual_num(res, "RC"), 601)
})

test_that("dsysuse: manual example loads lifeexp with sysuse", {
  res <- run_manual_example(
    c(
      "sysuse lifeexp",
      "describe",
      "notes"
    ),
    data = c("lifeexp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Life expectancy, 1998\\)")
  expect_manual_output_match(res, "lexp")
  expect_manual_output_match(res, "gnppc")
  expect_manual_output_match(res, "region")
  expect_manual_output_match(res, "_dta:")
})

test_that("dsysuse: R oracle validates the lifeexp dataset fixture", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lifeexp")))
  expect_gt(nrow(d), 0L)
  expect_true(all(c("lexp", "gnppc", "region") %in% names(d)))
})
