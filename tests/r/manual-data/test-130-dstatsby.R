# Stata 19 Data Management Reference Manual — statsby
# https://www.stata.com/manuals/dstatsby.pdf
#
# Example 1:
#   use "auto2.dta"
#   statsby _b, by(foreign) verbose nodots: regress price weight length mpg
#   list
#   statsby mpg=_b[mpg], by(foreign) nodots: regress price weight length mpg
#   list
#   statsby _se, by(foreign) verbose nodots: regress price weight length mpg
#   list
#
# Example 3:
#   statsby mean=r(mean) median=r(p50) ratio=(r(mean)/r(p50)), by(foreign) nodots:
#       summarize price, detail
#   list
#
# Example 4: statsby ... by(foreign rep78) subsets nodots: summarize price, detail

test_that("dstatsby: manual example 1 collects _b coefficients by foreign", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "statsby _b, by(foreign) verbose nodots: regress price weight length mpg",
      "list"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Command: regress price weight length mpg")
  expect_manual_output_match(res, "_b_weight: _b\\[weight\\]")
  expect_manual_output_match(res, "_b_length: _b\\[length\\]")
  expect_manual_output_match(res, "_b_mpg: _b\\[mpg\\]")
  expect_manual_output_match(res, "_b_cons: _b\\[_cons\\]")
  expect_manual_output_match(res, "By: foreign")
  expect_manual_output_match(res, "Domestic\\s+6\\.767233\\s+-109\\.9518\\s+142\\.7663\\s+2359\\.475")
  expect_manual_output_match(res, "Foreign\\s+4\\.784841\\s+13\\.39052\\s+-18\\.4072\\s+-6497\\.49")
})

test_that("dstatsby: manual example 1 collects selected coefficient and _se", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\", clear",
      "statsby mpg=_b[mpg], by(foreign) nodots: regress price weight length mpg",
      "list",
      "use \"auto2.dta\", clear",
      "statsby _se, by(foreign) verbose nodots: regress price weight length mpg",
      "list"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg: _b\\[mpg\\]")
  expect_manual_output_match(res, "Domestic\\s+142\\.7663\\s*$")
  expect_manual_output_match(res, "Foreign\\s+-18\\.4072\\s*$")
  expect_manual_output_match(res, "_se_weight: _se\\[weight\\]")
  expect_manual_output_match(res, "_se_cons: _se\\[_cons\\]")
  expect_manual_output_match(res, "Domestic\\s+1\\.226326\\s+39\\.48193\\s+134\\.7221\\s+7770\\.131")
  expect_manual_output_match(res, "Foreign\\s+1\\.670006\\s+50\\.70229\\s+59\\.37442\\s+6337\\.952")
})

test_that("dstatsby: manual example 3 collects summarize stored results", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\", clear",
      "statsby mean=r(mean) median=r(p50) ratio=(r(mean)/r(p50)), by(foreign) nodots: summarize price, detail",
      "list"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mean: r\\(mean\\)")
  expect_manual_output_match(res, "median: r\\(p50\\)")
  expect_manual_output_match(res, "ratio: r\\(mean\\)/r\\(p50\\)")
  expect_manual_output_match(res, "Domestic\\s+6072\\.423\\s+4782\\.5\\s+1\\.269717")
  expect_manual_output_match(res, "Foreign\\s+6384\\.682\\s+5759\\s+1\\.108644")
})

test_that("dstatsby: manual example 4 produces subset rows by foreign and rep78", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\", clear",
      "statsby mean=r(mean) median=r(p50) n=r(N), by(foreign rep78) subsets nodots: summarize price, detail",
      "list"
    ),
    data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Domestic\\s+Poor\\s+4564\\.5\\s+4564\\.5\\s+2")
  expect_manual_output_match(res, "Domestic\\s+Fair\\s+5967\\.625\\s+4638\\s+8")
  expect_manual_output_match(res, "Domestic\\s+Average\\s+6607\\.074\\s+4749\\s+27")
  expect_manual_output_match(res, "Foreign\\s+Good\\s+6261\\.444\\s+6229\\s+9")
  expect_manual_output_match(res, "Domestic\\s+\\.\\s+6179\\.25\\s+4853\\s+48")
  expect_manual_output_match(res, "\\.\\s+\\.\\s+6165\\.257\\s+5006\\.5\\s+74")
})

test_that("dstatsby: R oracle confirms auto2 and the regression coefficients", {
  d <- manual_read_df("auto2")
  expect_equal(nrow(d), 74L)
  dom <- subset(d, foreign == 0)
  for_fit <- lm(price ~ weight + length + mpg, data = subset(d, foreign == 1))
  expect_equal(nrow(dom), 52L)
  expect_equal(nrow(subset(d, foreign == 1)), 22L)
  expect_equal(unname(coef(for_fit)),
               c(-6497.49, 4.784841, 13.39052, -18.4072),
               tolerance = 1e-2)
})
