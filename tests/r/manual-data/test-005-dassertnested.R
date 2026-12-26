# Stata 19 Data Management Reference Manual — dassertnested
# https://www.stata.com/manuals/dassertnested.pdf
#
#   use "schools.dta"
#   assertnested district school student
#   egen tag_district = tag(school district)
#   bysort school: egen ndistrict = sum(tag_district)
#   bysort district: assertnested school student

test_that("dassertnested: manual example output", {
  res <- run_manual_example(
    c(
      "use \"schools.dta\"",
      "assertnested district school student",
      "egen tag_district = tag(school district)",
      "bysort school: egen ndistrict = sum(tag_district)",
      "bysort district: assertnested school student"
    )
    , data = c("schools")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dassertnested: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("schools")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

