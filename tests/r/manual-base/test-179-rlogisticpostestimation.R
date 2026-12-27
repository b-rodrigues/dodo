# Stata 19 Base Reference Manual — logisticpostestimation
# https://www.stata.com/manuals/rlogisticpostestimation.pdf
#
#   use "lbw.dta"
#   logistic low age lwt i.race smoke ptl ht ui
#   predict p
#   summarize p low
#   predict r, residuals
#   summarize r, detail
#   sort r
#   list id r low p age race in -5/l
#   predict pattern, number
#   summarize pattern
#   predict d, deviance
#   summarize d, detail
#   predict rs, rstandard
#   summarize r rs
#   correlate r rs
#   predict h, hat
#   scatter h r, xline(0) ytitle("Leverage")

test_that("logisticpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "logistic low age lwt i.race smoke ptl ht ui",
      "predict p",
      "summarize p low",
      "predict r, residuals",
      "summarize r, detail",
      "sort r",
      "list id r low p age race in -5/l",
      "predict pattern, number",
      "summarize pattern",
      "predict d, deviance",
      "summarize d, detail",
      "predict rs, rstandard",
      "summarize r rs",
      "correlate r rs",
      "predict h, hat",
      "scatter h r, xline(0) ytitle(\"Leverage\")"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # summarize p low
  expect_manual_row_approx(res, "^\\s*p\\s+", c(189, 0.3121693, 0.1913915, 0.0272559, 0.8391283), tol = 1e-6, label = "summarize p")
  expect_manual_row_approx(res, "^\\s*low\\s+", c(189, 0.3121693, 0.4646093, 0, 1), tol = 1e-6, label = "summarize low")

  # summarize r, detail
  expect_manual_row_approx(res, "^\\s*1%\\s+", c(-1.750923, -2.283885), tol = 1e-5, label = "r 1% / smallest")
  expect_manual_row_approx(res, "^\\s*5%\\s+", c(-1.129907, -1.750923), tol = 1e-5, label = "r 5%")
  expect_manual_row_approx(res, "^\\s*10%\\s+", c(-0.9581174, -1.636279, 189), tol = 1e-5, label = "r 10% / Obs")
  expect_manual_row_approx(res, "^\\s*25%\\s+", c(-0.6545911, -1.636279, 189), tol = 1e-5, label = "r 25% / Sum of wgt.")
  expect_manual_row_approx(res, "^\\s*50%\\s+", c(-0.3806923, -0.0242299), tol = 1e-5, label = "r 50% / Mean")
  expect_manual_row_approx(res, "^\\s*Largest\\s+Std\\. dev\\.\\s+", c(0.9970949), tol = 1e-5, label = "r Std. dev.")
  expect_manual_row_approx(res, "^\\s*75%\\s+", c(0.8162894, 2.23879), tol = 1e-5, label = "r 75%")
  expect_manual_row_approx(res, "^\\s*90%\\s+", c(1.510355, 2.317558, 0.9941981), tol = 1e-5, label = "r 90% / Variance")
  expect_manual_row_approx(res, "^\\s*95%\\s+", c(1.747948, 3.002206, 0.8618271), tol = 1e-5, label = "r 95% / Skewness")
  expect_manual_row_approx(res, "^\\s*99%\\s+", c(3.002206, 3.126763, 3.038448), tol = 1e-5, label = "r 99% / Kurtosis")

  # sort r; list id r low p age race in -5/l
  expect_manual_row_approx(res, "^\\s*185\\.\\s+", c(33, 2.224501, 1, 0.1681123, 19), tol = 1e-5, label = "obs 185")
  expect_manual_row_approx(res, "^\\s*186\\.\\s+", c(57, 2.23879, 1, 0.166329, 15), tol = 1e-5, label = "obs 186")
  expect_manual_row_approx(res, "^\\s*187\\.\\s+", c(16, 2.317558, 1, 0.1569594, 27), tol = 1e-5, label = "obs 187")
  expect_manual_row_approx(res, "^\\s*188\\.\\s+", c(77, 3.002206, 1, 0.0998678, 26), tol = 1e-5, label = "obs 188")
  expect_manual_row_approx(res, "^\\s*189\\.\\s+", c(36, 3.126763, 1, 0.0927932, 24), tol = 1e-5, label = "obs 189")

  # summarize pattern
  expect_manual_row_approx(res, "^\\s*pattern\\s+", c(189, 89.2328, 53.16573, 1, 182), tol = 1e-4, label = "summarize pattern")

  # summarize d, detail
  expect_manual_row_approx(res, "^\\s*1%\\s+", c(-1.843472, -1.911621), tol = 1e-5, label = "d 1% / smallest")
  expect_manual_row_approx(res, "^\\s*5%\\s+", c(-1.33477, -1.843472), tol = 1e-5, label = "d 5%")
  expect_manual_row_approx(res, "^\\s*10%\\s+", c(-1.148316, -1.843472, 189), tol = 1e-5, label = "d 10% / Obs")
  expect_manual_row_approx(res, "^\\s*25%\\s+", c(-0.8445325, -1.674869, 189), tol = 1e-5, label = "d 25% / Sum of wgt.")
  expect_manual_row_approx(res, "^\\s*50%\\s+", c(-0.5202702, -0.1228811), tol = 1e-5, label = "d 50% / Mean")
  expect_manual_row_approx(res, "^\\s*Largest\\s+Std\\. dev\\.\\s+", c(1.049237), tol = 1e-5, label = "d Std. dev.")
  expect_manual_row_approx(res, "^\\s*75%\\s+", c(0.9129041, 1.894089), tol = 1e-5, label = "d 75%")
  expect_manual_row_approx(res, "^\\s*90%\\s+", c(1.541558, 1.924457, 1.100898), tol = 1e-5, label = "d 90% / Variance")
  expect_manual_row_approx(res, "^\\s*95%\\s+", c(1.673338, 2.146583, 0.6598857), tol = 1e-5, label = "d 95% / Skewness")
  expect_manual_row_approx(res, "^\\s*99%\\s+", c(2.146583, 2.180542, 2.036938), tol = 1e-5, label = "d 99% / Kurtosis")

  # summarize r rs
  expect_manual_row_approx(res, "^\\s*r\\s+", c(189, -0.0242299, 0.9970949, -2.283885, 3.126763), tol = 1e-5, label = "summarize r")
  expect_manual_row_approx(res, "^\\s*rs\\s+", c(189, -0.0279135, 1.026406, -2.4478, 3.149081), tol = 1e-5, label = "summarize rs")

  # correlate r rs
  expect_manual_output_match(res, "\\(obs=189\\)")
  expect_manual_row_approx(res, "^\\s*rs\\s+", c(0.9998, 1.0000), tol = 1e-4, label = "correlate r rs")
})

test_that("logisticpostestimation: dx2, ddeviance, and dbeta influence statistics", {
  res <- run_manual_example(
    c(
      'use "lbw.dta"',
      "logistic low age lwt i.race smoke ptl ht ui",
      "predict p",
      "predict r, residuals",
      "predict pattern, number",
      "predict d, deviance",
      "predict rs, rstandard",
      "predict h, hat",
      "predict dx2, dx2",
      "scatter dx2 p",
      "predict dd, ddeviance",
      "predict db, dbeta",
      "scatter db p",
      "sort db",
      "list in l",
      'scatter dx2 p [aw=db], title("Symbol size proportional to dBeta") mfcolor(none)'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Row 189 (most influential observation: id = 188) from Stata 19 manual p. 10.
  # Dodo prints `list in l` on one wide line rather than wrapping at 80 cols, so verify all 12 values directly.
  row189 <- grep("^\\s*189\\.\\s+", res$lines, value = TRUE)
  expect_true(length(row189) == 1L, info = res$output)
  nums189 <- as.numeric(regmatches(row189, gregexpr("-?(?:\\d+\\.?\\d*|\\.\\d+)", row189, perl = TRUE))[[1]])
  # row189 contains: 189., id=188, low=0, age=25, lwt=95, (race/smoke text), ptl=3, ht=0, ui=1, ftv=0, bwt=3637, p..db
  expect_equal(nums189[1:5], c(189, 188, 0, 25, 95), tolerance = 1e-6)
  expect_equal(
    tail(nums189, 9),
    c(0.8391283, -2.283885, 117, -1.911621, -2.4478, 0.1294439, 5.991726, 4.197658, 0.8909163),
    tolerance = 1e-5
  )
})

