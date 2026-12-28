# Stata 19 Data Management Reference Manual — dir
# https://www.stata.com/manuals/ddir.pdf
#
# Example 1:
#   dir *.dta
#   dir *.dta, wide
#   ls *.dta
#   dir *.dta

dir_fixtures <- list(
  "cancer.dta" = character(),
  "Household Survey.dta" = character()
)

test_that("ddir: manual example 1 lists matching .dta files in each format", {
  res <- run_manual_example(
    c(
      "dir *.dta",
      "dir *.dta, wide",
      "ls *.dta",
      "dir *.dta"
    ),
    files = dir_fixtures
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "auto\\.dta")
  expect_manual_output_match(res, "cancer\\.dta")
  expect_manual_output_match(res, "Household Survey\\.dta")
  # The listing runs four times and each run names the three .dta files.
  expect_gte(sum(vapply(res$lines, function(x) grepl("cancer\\.dta", x), logical(1))), 4L)
})

test_that("ddir: R oracle checks the fixture directory contents", {
  res <- run_manual_example("dir *.dta", files = dir_fixtures)
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expected <- sort(c("auto.dta", "cancer.dta", "Household Survey.dta"))
  actual <- sort(list.files(res$workdir, pattern = "\\.dta$"))
  expect_setequal(expected, actual)
  for (name in actual) {
    expect_true(file.exists(file.path(res$workdir, name)), info = name)
    expect_manual_output_match(res, paste0(gsub("\\.", "\\\\.", name)))
  }
})
