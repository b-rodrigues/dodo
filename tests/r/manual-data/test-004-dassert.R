# Stata 19 Data Management Reference Manual — assert
# https://www.stata.com/manuals/dassert.pdf
#
# Example 1 creates check.do with four assertions, then runs
#   use "nlswork.dta"
#   do check
#   do check, nostop
# Example 2:
#   assert age>=18 & !missing(age), fast
# Example 3 adds
#   by idcode (year), sort: assert age>=age[_n-1]+1 if _n>1

check_do <- c(
  "assert age>=18 & !missing(age)",
  "assert !missing(union)",
  "assert ttl_exp>=0 & !missing(ttl_exp)",
  "assert grade>=14 & !missing(grade) if collgrad==1"
)

test_that("dassert: manual example 1 reports contradictions in nlswork", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "do check, nostop"
    ),
    data = c("nlswork"),
    files = list("check.do" = check_do)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "159\\s+contradictions\\s+in\\s+28,?534\\s+observations")
  expect_manual_output_match(res, "9,?296\\s+contradictions\\s+in\\s+28,?534\\s+observations")
  expect_manual_output_match(res, "42\\s+contradictions\\s+in\\s+4,?795\\s+observations")
  expect_manual_output_match(res, "assertion is false")
})

test_that("dassert: manual example 1 stops at the first false assertion", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "do check"
    ),
    data = c("nlswork"),
    files = list("check.do" = check_do)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "159\\s+contradictions\\s+in\\s+28,?534\\s+observations")
  expect_manual_output_match(res, "assertion is false")
  expect_manual_output_match(res, "r\\(9\\)")
})

test_that("dassert: manual example 2 fast option omits the contradiction count", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "assert age>=18 & !missing(age), fast"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "assertion is false")
  expect_manual_output_match(res, "r\\(9\\)")
})

test_that("dassert: R oracle recomputes the manual contradiction counts", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nlswork")))
  expect_equal(nrow(d), 28534L)
  expect_equal(sum(!(d$age >= 18 & !is.na(d$age))), 159L)
  expect_equal(sum(is.na(d$union)), 9296L)
  expect_equal(sum(!(d$ttl_exp >= 0 & !is.na(d$ttl_exp))), 0L)
  expect_equal(sum(!(d$grade >= 14 & !is.na(d$grade)) & d$collgrad == 1), 42L)
  expect_equal(sum(d$collgrad == 1), 4795L)
})
