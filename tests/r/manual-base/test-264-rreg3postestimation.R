# Stata 19 Base Reference Manual — reg3postestimation
# https://www.stata.com/manuals/rreg3postestimation.pdf
#
# Example 1: Using predict (supDem.dta, 49 obs)
#   use "supDem.dta", clear
#   global demand "(qDemand: quantity price pcompete income)"
#   global supply "(qSupply: quantity price praw)"
#   reg3 $demand $supply, endog(price)
#   summarize pcompete, meanonly
#   replace pcompete = r(mean)
#   summarize income, meanonly
#   replace income = r(mean)
#   summarize praw, meanonly
#   replace praw = r(mean)
#   predict demand, equation(qDemand)
#   predict supply, equation(qSupply)
#   graph twoway line demand price, sort || line supply price, ///
#       ytitle(" ") legend(label(1 "Fitted values: qDemand") label(2 "Fitted values: qSupply"))
#
# Additional predict syntax (pp. 2-3):
#   predict newvar                       (default: xb for equation #1)
#   predict newvar, stdp equation(eq)
#   predict newvar, residuals equation(eq)
#   predict newvar, difference equation(eq1, eq2)
#   predict newvar, stddp equation(eq1, eq2)
#
# Example 2: Obtaining forecasts (klein2.dta, 22 obs)
#   use "klein2.dta", clear
#   reg3 (c p L.p w) (i p L.p L.k) (wp y L.y yr), endog(w p y) exog(t wg g)
#   estimates store kleineqs
#   forecast create kleinmodel
#   forecast estimates kleineqs
#   forecast identity y = c + i + g
#   forecast identity p = y - t - wp
#   forecast identity k = L.k + i
#   forecast identity w = wg + wp
#   forecast solve, begin(1937)
#   tsline c f_c

test_that("reg3postestimation Ex 1: predict fitted curves at mean exogenous values", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      'global demand "(qDemand: quantity price pcompete income)"',
      'global supply "(qSupply: quantity price praw)"',
      "reg3 $demand $supply, endog(price)",
      "summarize pcompete, meanonly",
      "replace pcompete = r(mean)",
      "summarize income, meanonly",
      "replace income = r(mean)",
      "summarize praw, meanonly",
      "replace praw = r(mean)",
      "predict demand, equation(qDemand)",
      "predict supply, equation(qSupply)",
      "summarize demand supply",
      'graph twoway line demand price, sort || line supply price, ytitle(" ") legend(label(1 "Fitted values: qDemand") label(2 "Fitted values: qSupply")) saving(fitted.gph, replace)',
      "graph export fitted.svg, replace"
    ),
    data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Equation summary rows from [R] reg3 Ex 2
  expect_manual_output_match(res, "Three-stage least-squares regression")
  expect_manual_row_approx(res, "^\\s*qDemand\\s+", c(49, 3, 3.739686, -0.8540, 8.68, 0.0338), tol = 5e-3, label = "qDemand summary")
  expect_manual_row_approx(res, "^\\s*qSupply\\s+", c(49, 2, 1.752501, 0.5928, 39.25, 0.0000), tol = 5e-3, label = "qSupply summary")

  # Coefficient rows (tight tolerances matching printed digits)
  expect_manual_row_approx(res, "^\\s*price\\s+", c(-1.014345, 0.3742036, -2.71, 0.007, -1.74777, -0.2809194), tol = 5e-3, label = "qDemand price")
  expect_manual_row_approx(res, "^\\s*pcompete\\s+", c(0.2647206, 0.1464194, 1.81, 0.071, -0.0222561, 0.5516973), tol = 5e-3, label = "qDemand pcompete")
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.5299146, 0.1898161, 2.79, 0.005, 0.1578819, 0.9019472), tol = 5e-3, label = "qDemand income")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(40.08749, 10.77072, 3.72, 0.000, 18.97726, 61.19772), tol = 5e-3, label = "qDemand _cons")
  expect_manual_row_approx(res, "^\\s*price\\s+", c(0.5773133, 0.1749974, 3.30, 0.001, 0.2343247, 0.9203019), tol = 5e-3, label = "qSupply price")
  expect_manual_row_approx(res, "^\\s*praw\\s+", c(-0.7835496, 0.1312414, -5.97, 0.000, -1.040778, -0.5263213), tol = 5e-3, label = "qSupply praw")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-2.550694, 5.273067, -0.48, 0.629, -12.88571, 7.784327), tol = 5e-3, label = "qSupply _cons")

  # Replace messages & predict default messages
  expect_identical(sum(grepl("\\(49 real changes made\\)", res$lines)), 3L, info = res$output)
  expect_identical(sum(grepl("option xb assumed; fitted values", res$lines)), 2L, info = res$output)

  # Exact summary stats at mean exogenous values (verified against R 3SLS oracle)
  expect_manual_row_approx(res, "^\\s*demand\\s+", c(49, 12.61818, 2.924035, 6.767961, 19.03653), tol = 1e-4, label = "demand summary")
  expect_manual_row_approx(res, "^\\s*supply\\s+", c(49, 12.61818, 1.664212, 8.965176, 15.94782), tol = 1e-4, label = "supply summary")

  # Exported twoway SVG structure
  expect_manual_plot_saved(res, "fitted.svg")
  svg_path <- file.path(res$workdir, "fitted.svg")
  if (file.exists(svg_path)) {
    svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("<svg", svg, fixed = TRUE))
    expect_equal(length(gregexpr("<path\\b", svg)[[1]]), 2L, info = "fitted.svg should have 2 line curves")
    expect_true(grepl(">price<", svg, fixed = TRUE), info = "fitted.svg missing x-axis label 'price'")
    expect_true(grepl("Fitted values: qDemand", svg, fixed = TRUE), info = "fitted.svg missing qDemand legend")
    expect_true(grepl("Fitted values: qSupply", svg, fixed = TRUE), info = "fitted.svg missing qSupply legend")
  }
})

test_that("reg3postestimation: predict default equation(#1) matches explicit xb equation(qDemand)", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      'global demand "(qDemand: quantity price pcompete income)"',
      'global supply "(qSupply: quantity price praw)"',
      "reg3 $demand $supply, endog(price)",
      "predict def_xb",
      "predict eq1_xb, xb equation(#1)",
      "summarize def_xb eq1_xb"
    ),
    data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Per manual p. 3: omitting equation() is equivalent to equation(#1).
  expect_manual_row_approx(res, "^\\s*eq1_xb\\s+", c(49, 12.61818, 2.446962, 8.400857, 18.65600), tol = 1e-4, label = "eq1_xb")
  expect_manual_row_approx(res, "^\\s*def_xb\\s+", c(49, 12.61818, 2.446962, 8.400857, 18.65600), tol = 1e-4, label = "def_xb == equation(#1)")
})

test_that("reg3postestimation: predict stdp and residuals statistics", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      'global demand "(qDemand: quantity price pcompete income)"',
      'global supply "(qSupply: quantity price praw)"',
      "reg3 $demand $supply, endog(price)",
      "summarize pcompete, meanonly",
      "replace pcompete = r(mean)",
      "summarize income, meanonly",
      "replace income = r(mean)",
      "summarize praw, meanonly",
      "replace praw = r(mean)",
      "predict demand_se, stdp equation(qDemand)",
      "predict supply_res, residuals equation(#2)",
      "summarize demand_se supply_res"
    ),
    data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*demand_se\\s+", c(49, 1.063252, 0.5476551, 0.5333305, 2.427127), tol = 1e-4, label = "stdp equation(qDemand)")
  expect_manual_row_approx(res, "^\\s*supply_res\\s+", c(49, 0.0, 2.919548, -5.063397, 6.128250), tol = 1e-4, label = "residuals equation(#2)")
})

test_that("reg3postestimation: predict difference and stddp between two equations", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      'global demand "(qDemand: quantity price pcompete income)"',
      'global supply "(qSupply: quantity price praw)"',
      "reg3 $demand $supply, endog(price)",
      "summarize pcompete, meanonly",
      "replace pcompete = r(mean)",
      "summarize income, meanonly",
      "replace income = r(mean)",
      "summarize praw, meanonly",
      "replace praw = r(mean)",
      "predict diff_ds, difference equation(qDemand, qSupply)",
      "predict stddp_ds, stddp equation(qDemand, qSupply)",
      "summarize diff_ds stddp_ds"
    ),
    data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*diff_ds\\s+", c(49, 0.0, 4.588247, -9.179860, 10.07136), tol = 1e-4, label = "difference(qDemand, qSupply)")
  expect_manual_row_approx(res, "^\\s*stddp_ds\\s+", c(49, 1.107856, 0.6726978, 0.4145503, 2.746576), tol = 1e-4, label = "stddp(qDemand, qSupply)")
})

test_that("reg3postestimation Ex 2: Klein model dynamic forecasts with forecast and tsline", {
  res <- run_manual_example(
    c(
      'use "klein2.dta", clear',
      "reg3 (c p L.p w) (i p L.p L.k) (wp y L.y yr), endog(w p y) exog(t wg g)",
      "estimates store kleineqs",
      "forecast create kleinmodel",
      "forecast estimates kleineqs",
      "forecast identity y = c + i + g",
      "forecast identity p = y - t - wp",
      "forecast identity k = L.k + i",
      "forecast identity w = wg + wp",
      "forecast solve, begin(1937)",
      "tsline c f_c",
      "graph export klein_fc.svg, replace"
    ),
    data = c("klein2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Forecast model kleinmodel started\\.")
  expect_manual_output_match(res, "Added estimation results from reg3\\.")
  expect_manual_output_match(res, "Forecast model kleinmodel now contains 3 endogenous variables\\.")
  expect_manual_output_match(res, "Forecast model kleinmodel now contains 4 endogenous variables\\.")
  expect_manual_output_match(res, "Forecast model kleinmodel now contains 5 endogenous variables\\.")
  expect_manual_output_match(res, "Forecast model kleinmodel now contains 6 endogenous variables\\.")
  expect_manual_output_match(res, "Forecast model kleinmodel now contains 7 endogenous variables\\.")
  expect_manual_output_match(res, "Computing dynamic forecasts for model kleinmodel\\.")
  expect_manual_output_match(res, "Starting period:\\s+1937")
  expect_manual_output_match(res, "Ending period:\\s+1941")
  expect_manual_output_match(res, "Forecast prefix:\\s+f_")
  expect_manual_output_match(res, "Forecast 7 variables spanning 5 periods\\.")
  expect_manual_plot_saved(res, "klein_fc.svg")
})

test_that("reg3postestimation: R oracle verifies 3SLS supDem predictions, stdp, residuals, difference, stddp", {
  sup <- as.data.frame(haven::read_dta(manual_data_path("supDem")))
  Z <- cbind(1, sup$pcompete, sup$income, sup$praw)
  Pz <- Z %*% solve(crossprod(Z)) %*% t(Z)
  X1 <- cbind(sup$price, sup$pcompete, sup$income, 1)
  X2 <- cbind(sup$price, sup$praw, 1)
  y <- sup$quantity
  n <- nrow(sup)
  b1_2 <- solve(t(X1) %*% Pz %*% X1, t(X1) %*% Pz %*% y)
  b2_2 <- solve(t(X2) %*% Pz %*% X2, t(X2) %*% Pz %*% y)
  e1 <- y - X1 %*% b1_2
  e2 <- y - X2 %*% b2_2
  S <- matrix(c(sum(e1^2), sum(e1 * e2), sum(e1 * e2), sum(e2^2)), 2, 2) / n
  X <- rbind(cbind(X1, matrix(0, n, 3)), cbind(matrix(0, n, 4), X2))
  W <- kronecker(solve(S), Pz)
  V <- solve(t(X) %*% W %*% X)
  b <- as.numeric(V %*% (t(X) %*% W %*% c(y, y)))

  expect_equal(b, c(-1.0143449, 0.2647206, 0.5299146, 40.0874922, 0.5773133, -0.7835496, -2.5506938), tolerance = 1e-6)

  X1m <- cbind(sup$price, mean(sup$pcompete), mean(sup$income), 1)
  X2m <- cbind(sup$price, mean(sup$praw), 1)
  dem <- as.numeric(X1m %*% b[1:4])
  sup_hat <- as.numeric(X2m %*% b[5:7])
  expect_equal(mean(dem), 12.6181767, tolerance = 1e-6)
  expect_equal(sd(dem), 2.9240356, tolerance = 1e-6)
  expect_equal(mean(sup_hat), 12.6181767, tolerance = 1e-6)
  expect_equal(sd(sup_hat), 1.6642116, tolerance = 1e-6)
  stdp1 <- sqrt(rowSums((X1m %*% V[1:4, 1:4]) * X1m))
  expect_equal(mean(stdp1), 1.0632521, tolerance = 1e-6)
  expect_equal(sd(y - sup_hat), 2.9195476, tolerance = 1e-6)
  Xd <- cbind(X1m, -X2m)
  stddp <- sqrt(rowSums((Xd %*% V) * Xd))
  expect_equal(mean(stddp), 1.1078556, tolerance = 1e-6)
})
