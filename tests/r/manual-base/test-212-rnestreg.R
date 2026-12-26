# Stata 19 Base Reference Manual — nestreg
# https://www.stata.com/manuals/rnestreg.pdf
#
#   use "census4.dta"
#   nestreg: regress brate (medage) (c.medage#c.medage) (i.region)
#   regress brate medage
#   regress brate medage c.medage#c.medage
#   regress brate medage c.medage#c.medage i.region
#   use "lbw.dta"
#   nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)

test_that("nestreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census4.dta\"",
      "nestreg: regress brate (medage) (c.medage#c.medage) (i.region)",
      "regress brate medage",
      "regress brate medage c.medage#c.medage",
      "regress brate medage c.medage#c.medage i.region",
      "use \"lbw.dta\"",
      "nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)"
    )
    , data = c("census4", "lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+32675\\.1044\\s+1\\s+32675\\.1044\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+9521\\.71561\\s+48\\s+198\\.369075\\s+R-squared\\s+=\\s+0\\.7743")
  expect_manual_output_match(res, "medage\\s+-15\\.24893\\s+1\\.188141\\s+-12\\.83\\s+0\\.000\\s+-17\\.63785\\s+-12\\.86002")
  expect_manual_output_match(res, "_cons\\s+618\\.3935\\s+35\\.15416\\s+17\\.59\\s+0\\.000\\s+547\\.7113\\s+689\\.0756")
})

test_that("nestreg: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census4")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

