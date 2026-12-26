# Stata 19 Base Reference Manual — nlcom
# https://www.stata.com/manuals/rnlcom.pdf
#
#   use "trafint.dta"
#   summarize accidents
#   nbreg accidents
#   nbreg, coeflegend
#   nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))

test_that("nlcom: manual example output", {
  res <- run_manual_example(
    c(
      "use \"trafint.dta\"",
      "summarize accidents",
      "nbreg accidents",
      "nbreg, coeflegend",
      "nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))"
    )
    , data = c("trafint")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "accidents\\s+12\\s+13\\.83333\\s+14\\.47778\\s+0\\s+41")
  expect_manual_output_match(res, "Negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+12")
  expect_manual_output_match(res, "_cons\\s+2\\.627081\\s+\\.3192233\\s+8\\.23\\s+0\\.000\\s+2\\.001415\\s+3\\.252747")
  expect_manual_output_match(res, "alpha\\s+1\\.150553\\s+\\.4817534\\s+\\.5064026\\s+2\\.61407")
})

test_that("nlcom: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("trafint")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 12L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

