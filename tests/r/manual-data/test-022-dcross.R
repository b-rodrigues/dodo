# Stata 19 Data Management Reference Manual — cross
# https://www.stata.com/manuals/dcross.pdf
#
# Example 1:
#   input str6 sex
#       1. male
#       2. female
#       3. end
#   save sex
#   drop _all
#   input agecat
#       1. 20
#       2. 30
#       3. 40
#       4. end
#   cross using sex
#   list

test_that("dcross: manual example 1 forms every pairwise combination", {
  res <- run_manual_example(
    c(
      "input str6 sex",
      "male",
      "female",
      "end",
      "save sex",
      "drop _all",
      "input agecat",
      "20",
      "30",
      "40",
      "end",
      "cross using sex",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+20\\s+male")
  expect_manual_output_match(res, "2\\.\\s+30\\s+male")
  expect_manual_output_match(res, "3\\.\\s+40\\s+male")
  expect_manual_output_match(res, "4\\.\\s+20\\s+female")
  expect_manual_output_match(res, "5\\.\\s+30\\s+female")
  expect_manual_output_match(res, "6\\.\\s+40\\s+female")
})

test_that("dcross: R oracle reproduces the age-by-sex cross product", {
  ages <- c(20, 30, 40)
  sexes <- c("male", "female")
  cross <- merge(data.frame(agecat = ages), data.frame(sex = sexes), all = TRUE)
  # Manual list order is sex-outer, agecat-inner.
  cross <- cross[order(match(cross$sex, sexes), cross$agecat), ]
  expect_equal(cross$agecat, c(20, 30, 40, 20, 30, 40))
  expect_equal(cross$sex, c("male", "male", "male", "female", "female", "female"))
  expect_equal(nrow(cross), 6L)
})
