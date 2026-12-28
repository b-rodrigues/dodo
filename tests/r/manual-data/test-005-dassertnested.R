# Stata 19 Data Management Reference Manual — assertnested
# https://www.stata.com/manuals/dassertnested.pdf
#
# Example 1:
#   use "schools.dta"
#   assertnested district school student
#   egen tag_district = tag(school district)
#   bysort school: egen ndistrict = sum(tag_district)
#   list district school if tag_district == 1 & ndistrict > 1, noobs
#   bysort district: assertnested school student

test_that("dassertnested: manual example 1 detects the nonnested school", {
  res <- run_manual_example(
    c(
      "use \"schools.dta\"",
      "assertnested district school student"
    ),
    data = c("schools")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "school\\s+not\\s+nested\\s+within\\s+district")
  expect_manual_output_match(res, "r\\(459\\)")
})

test_that("dassertnested: manual example 1 identifies and resolves the duplicate", {
  res <- run_manual_example(
    c(
      "use \"schools.dta\"",
      "egen tag_district = tag(school district)",
      "bysort school: egen ndistrict = sum(tag_district)",
      "list district school if tag_district == 1 & ndistrict > 1, noobs",
      "bysort district: assertnested school student"
    ),
    data = c("schools")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Richardson\\s+Spring Creek Elementary School")
  expect_manual_output_match(res, "College Station\\s+Spring Creek Elementary School")
})

test_that("dassertnested: R oracle checks the duplicated school in schools.dta", {
  d <- as.data.frame(haven::read_dta(manual_data_path("schools")))
  expect_equal(nrow(d), 532L)
  districts_per_school <- tapply(d$district, d$school, function(x) length(unique(x)))
  expect_equal(
    sort(names(districts_per_school[districts_per_school > 1])),
    "Spring Creek Elementary School"
  )
  expect_equal(
    sort(unique(d$district[d$school == "Spring Creek Elementary School"])),
    c("College Station", "Richardson")
  )
  expect_equal(length(unique(d$student)), nrow(d))
})
