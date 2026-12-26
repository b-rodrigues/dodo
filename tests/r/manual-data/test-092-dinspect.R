# Stata 19 Data Management Reference Manual — inspect
# https://www.stata.com/manuals/dinspect.pdf
#
# Example 1: use auto; inspect mpg
# Example 2: use bobsdata; inspect region  (1 undocumented value)
# Example 3: use census; inspect region    (all values documented)
# Example 4: use citytemp; inspect tempjan

test_that("dinspect: manual example 1 inspects auto mpg", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "inspect mpg",
    "display \"N=\" r(N)",
    "display \"POS=\" r(N pos)",
    "display \"POSINT=\" r(N posint)",
    "display \"UNIQUE=\" r(N unique)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg:\\s+Mileage \\(mpg\\)\\s+Number of observations")
  expect_manual_output_match(res, "Positive\\s+74\\s+74\\s+-")
  expect_manual_output_match(res, "Total\\s+74\\s+74\\s+-")
  expect_manual_output_match(res, "Missing\\s+-")
  expect_manual_output_match(res, "12\\s+41\\s+74")
  expect_manual_output_match(res, "\\(21 unique values\\)")
  expect_identical(manual_num(res, "N"), 74)
  expect_identical(manual_num(res, "POS"), 74)
  expect_identical(manual_num(res, "POSINT"), 74)
  expect_identical(manual_num(res, "UNIQUE"), 21)
})

test_that("dinspect: manual example 2 detects an undocumented region code", {
  res <- run_manual_example(
    c("use \"bobsdata.dta\"", "inspect region"),
    data = c("bobsdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1980 Census data by state\\)")
  expect_manual_output_match(res, "region:\\s+Census region\\s+Number of observations")
  expect_manual_output_match(res, "Positive\\s+50\\s+50\\s+-")
  expect_manual_output_match(res, "Total\\s+50\\s+50\\s+-")
  expect_manual_output_match(res, "1\\s+5\\s+50")
  expect_manual_output_match(res, "\\(5 unique values\\)")
  expect_manual_output_match(res, "region is labeled but 1 value is NOT documented in the label\\.")
})

test_that("dinspect: manual example 3 confirms census region labels are complete", {
  res <- run_manual_example(
    c("use \"census.dta\"", "inspect region"),
    data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Positive\\s+50\\s+50\\s+-")
  expect_manual_output_match(res, "Total\\s+50\\s+50\\s+-")
  expect_manual_output_match(res, "1\\s+4\\s+50")
  expect_manual_output_match(res, "\\(4 unique values\\)")
  expect_manual_output_match(res, "region is labeled and all values are documented in the label\\.")
})

test_that("dinspect: manual example 4 inspects citytemp tempjan", {
  res <- run_manual_example(
    c("use \"citytemp.dta\"", "inspect tempjan"),
    data = c("citytemp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(City temperature data\\)")
  expect_manual_output_match(res, "tempjan:\\s+Average January temperature\\s+Number of observations")
  expect_manual_output_match(res, "Positive\\s+954\\s+78\\s+876")
  expect_manual_output_match(res, "Total\\s+954\\s+78\\s+876")
  expect_manual_output_match(res, "Missing\\s+2")
  expect_manual_output_match(res, "2\\.2\\s+72\\.6\\s+956")
  expect_manual_output_match(res, "\\(More than 99 unique values\\)")
})

test_that("dinspect: R oracle confirms the inspect summary counts", {
  auto <- manual_read_df("auto")
  expect_equal(sum(auto$mpg > 0), 74L)
  expect_equal(sum(auto$mpg == as.integer(auto$mpg)), 74L)
  expect_equal(length(unique(auto$mpg)), 21L)
  expect_equal(range(auto$mpg), c(12, 41))

  bob <- manual_read_df("bobsdata")
  expect_equal(length(unique(bob$region)), 5L)
  expect_equal(nrow(bob), 50L)
  census <- manual_read_df("census")
  expect_equal(length(unique(census$region)), 4L)

  city <- manual_read_df("citytemp")
  expect_equal(nrow(city), 956L)
  expect_equal(sum(is.na(city$tempjan)), 2L)
  expect_equal(sum(city$tempjan > 0, na.rm = TRUE), 954L)
  expect_equal(sum(city$tempjan == as.integer(city$tempjan), na.rm = TRUE), 78L)
  expect_equal(length(unique(na.omit(city$tempjan))), 310L)
})
