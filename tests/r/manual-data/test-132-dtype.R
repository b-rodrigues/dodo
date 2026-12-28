# Stata 19 Data Management Reference Manual — type
# https://www.stata.com/manuals/dtype.pdf
#
# Example 1:
#   type sunspots.raw
#   type sunspots.raw, showtabs
#
# Example 2:
#   type myres.smcl   (a log saved in a previous session)

sunspots_lines <- c(
  "1902 -10   5\t1903 13 24\t1904   18 42",
  "1905 15 63\t1906 29 54\t1907   21 62",
  "1908 10 49\t1909   8 44\t1910    1 19",
  "1911 -7    6\t1912 -11 4\t1913   -3 1",
  "1914 -2 10\t1915   4 47\t1916   15 57",
  "1917 35 104\t1918 27 81\t1919    8 64",
  "1920   3 38\t1921 -5 25"
)

test_that("dtype: manual example 1 displays sunspots.raw plainly and with tabs", {
  res <- run_manual_example(
    c(
      "type sunspots.raw",
      "type sunspots.raw, showtabs"
    ),
    files = list("sunspots.raw" = sunspots_lines)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1902 -10\\s+5\\s+1903 13 24\\s+1904\\s+18 42")
  expect_manual_output_match(res, "1905 15 63\\s+1906 29 54\\s+1907\\s+21 62")
  expect_manual_output_match(res, "1920\\s+3 38\\s+1921 -5 25")
  expect_manual_output_match(res, "1902 -10\\s+5<T>1903 13 24<T>1904\\s+18 42")
  expect_manual_output_match(res, "1917 35 104<T>1918 27 81<T>1919\\s+8 64")
})

test_that("dtype: manual example 2 displays a saved SMCL log", {
  myres <- c(
    "  name:     <unnamed>",
    "   log:     /work/joe/dof/myres.smcl",
    "log type:  smcl",
    "opened on: 20 Jan 2025, 15:37:48",
    ". use lbw",
    "(Hosmer & Lemeshow data)",
    ". logistic low age lwt i.race smoke ptl ht ui",
    "Logistic regression                                        Number of obs = 189",
    "Log likelihood = -100.724                                  Pseudo R2     = 0.1416",
    ". log close",
    "  name:      <unnamed>",
    "   log:      /work/joe/dof/myres.smcl",
    "log type:   smcl",
    "closed on:  20 Jan 2025, 15:38:30"
  )
  res <- run_manual_example(
    "type myres.smcl",
    files = list("myres.smcl" = myres)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "log type:\\s+smcl")
  expect_manual_output_match(res, "\\. use lbw")
  expect_manual_output_match(res, "Logistic regression\\s+Number of obs\\s*=\\s*189")
  expect_manual_output_match(res, "Log likelihood =\\s*-100\\.724")
  expect_manual_output_match(res, "closed on:\\s+20 Jan 2025, 15:38:30")
})
