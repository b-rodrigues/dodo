# Stata 19 Base Reference Manual — eivreg
# https://www.stata.com/manuals/reivreg.pdf
#
# Example 1 and 2 use auto.dta:
#   regress price weight foreign
#   eivreg price weight foreign, reliab(weight .85)
#   eivreg price weight foreign, reliab(weight .6742)   // reliability too small
#   eivreg price weight foreign mpg, reliab(weight .85 mpg .95)

test_that("eivreg: manual examples 1-2 errors-in-variables regression", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress price weight foreign",
      "eivreg price weight foreign, reliab(weight .85)",
      "eivreg price weight foreign mpg, reliab(weight .85 mpg .95)",
      "capture noisily eivreg price weight foreign, reliab(weight .6742)",
      'display "EIV_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # OLS comparison.
  expect_manual_output_match(res, "weight\\s+3\\.320737\\s+\\.3958784\\s+8\\.39\\s+0\\.000\\s+2\\.531378\\s+4\\.110096")
  expect_manual_output_match(res, "foreign\\s+3637\\.001\\s+668\\.583\\s+5\\.44\\s+0\\.000\\s+2303\\.885\\s+4970\\.118")
  expect_manual_output_match(res, "_cons\\s+-4942\\.844\\s+1345\\.591\\s+-3\\.67\\s+0\\.000\\s+-7625\\.876\\s+-2259\\.812")

  # Example 1.
  expect_manual_output_match(res, "Errors-in-variables regression\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "weight\\s+0\\.8500")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*18\\.46")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6483")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*1773\\.54")
  expect_manual_output_match(res, "weight\\s+4\\.31985\\s+\\.7134251\\s+6\\.06\\s+0\\.000\\s+2\\.89732\\s+5\\.742379")
  expect_manual_output_match(res, "foreign\\s+4637\\.32\\s+849\\.0221\\s+5\\.46\\s+0\\.000\\s+2944\\.418\\s+6330\\.222")
  expect_manual_output_match(res, "_cons\\s+-8257\\.017\\s+2390\\.337\\s+-3\\.45\\s+0\\.001\\s+-13023\\.21\\s+-3490\\.821")

  # Error for reliability below the OLS R2 of weight on the other variables.
  expect_manual_output_match(res, "reliability r\\(\\) too small")
  expect_manual_output_match(res, "r\\(399\\)")
  expect_equal(manual_num(res, "EIV_RC"), 399)

  # Example 2.
  expect_manual_output_match(res, "weight\\s+0\\.8500")
  expect_manual_output_match(res, "mpg\\s+0\\.9500")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*70\\)\\s*=\\s*9\\.58")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.8522")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*1158\\.04")
  expect_manual_output_match(res, "weight\\s+9\\.69903\\s+3\\.768985\\s+2\\.57\\s+0\\.012\\s+2\\.182027\\s+17\\.21603")
  expect_manual_output_match(res, "foreign\\s+6918\\.624\\s+2259\\.531\\s+3\\.06\\s+0\\.003\\s+2412\\.132\\s+11425\\.12")
  expect_manual_output_match(res, "mpg\\s+627\\.6764\\s+431\\.0284\\s+1\\.46\\s+0\\.150\\s+-231\\.9826\\s+1487\\.335")
  expect_manual_output_match(res, "_cons\\s+-38545\\.27\\s+20960\\.72\\s+-1\\.84\\s+0\\.070\\s+-80350\\.11\\s+3259\\.564")
})

test_that("eivreg: R oracle reproduces errors-in-variables coefficients and fit", {
  a <- manual_auto_df()
  eivreg <- function(y, X, reliab) {
    X <- as.matrix(X)
    S <- matrix(0, ncol(X), ncol(X))
    for (nm in names(reliab)) {
      j <- match(nm, colnames(X))
      S[j, j] <- (1 - reliab[[nm]]) * sum((X[, j] - mean(X[, j]))^2)
    }
    A <- crossprod(X) - S
    b <- solve(A, crossprod(X, y))
    rss <- sum(y^2) - drop(t(b) %*% A %*% b)
    r2 <- 1 - rss / sum((y - mean(y))^2)
    n <- nrow(X)
    rmse <- sqrt(rss / (n - ncol(X)))
    list(coef = as.numeric(b), names = colnames(X), r2 = r2, rmse = rmse)
  }
  y <- as.numeric(a$price)
  X1 <- cbind(weight = as.numeric(a$weight), foreign = as.numeric(a$foreign))
  X1 <- cbind(`(Intercept)` = 1, X1)

  f1 <- eivreg(y, X1, list(weight = 0.85))
  expect_equal(f1$coef, c(-8257.017, 4.31985, 4637.32), tolerance = 5e-3)
  expect_equal(f1$r2, 0.6483, tolerance = 5e-4)
  expect_equal(f1$rmse, 1773.54, tolerance = 5e-2)

  X2 <- cbind(`(Intercept)` = 1, weight = as.numeric(a$weight),
              foreign = as.numeric(a$foreign), mpg = as.numeric(a$mpg))
  f2 <- eivreg(y, X2, list(weight = 0.85, mpg = 0.95))
  expect_equal(f2$coef, c(-38545.27, 9.69903, 6918.624, 627.6764),
               tolerance = 2e-2)
  expect_equal(f2$r2, 0.8522, tolerance = 5e-4)
  expect_equal(f2$rmse, 1158.04, tolerance = 5e-2)

  # Reliability .6742 is just below the manual's threshold .6743.
  threshold <- summary(lm(as.numeric(a$weight) ~ as.numeric(a$foreign) +
                            as.numeric(a$price)))$r.squared
  expect_equal(threshold, 0.6743, tolerance = 5e-4)
  expect_lt(0.6742, threshold)
})
