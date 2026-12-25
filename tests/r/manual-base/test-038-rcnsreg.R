# Stata 19 Base Reference Manual — cnsreg
# https://www.stata.com/manuals/rcnsreg.pdf
#
# Example 1 constrains price = weight when regressing mpg on price and weight:
#   constraint 1 price = weight
#   cnsreg mpg price weight, constraint(1)
# Example 2 imposes five constraints on six regressors plus a constant and uses
# abbreviated c(1-3,5-6).

test_that("cnsreg: manual examples 1-2 constrained regression output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "constraint 1 price = weight",
      "cnsreg mpg price weight, constraint(1)",
      "generate x = price + weight",
      "regress mpg x",
      "constraint 1 price=weight",
      "constraint 2 displ=weight",
      "constraint 3 length=weight",
      "constraint 5 gear_ratio = -foreign",
      "constraint 6 gear_ratio = _cons/20",
      "cnsreg mpg price weight displ gear_ratio foreign length, c(1-3,5-6)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1.
  expect_manual_output_match(res, "Constrained linear regression\\s+Number of obs =\\s+74")
  expect_manual_output_match(res, "F\\(1, 72\\)\\s*=\\s*37\\.59")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*4\\.7220")
  expect_manual_output_match(res, "\\( 1\\)\\s+price - weight = 0")
  expect_manual_output_match(res, "price\\s+-?\\.?0009875\\s+\\.0001611\\s+-6\\.13\\s+0\\.000\\s+-?\\.?0013086\\s+-?\\.?0006664")
  expect_manual_output_match(res, "weight\\s+-?\\.?0009875\\s+\\.0001611\\s+-6\\.13\\s+0\\.000\\s+-?\\.?0013086\\s+-?\\.?0006664")
  expect_manual_output_match(res, "_cons\\s+30\\.36718\\s+1\\.577958\\s+19\\.24\\s+0\\.000\\s+27\\.22158\\s+33\\.51278")
  expect_manual_output_match(res, "x\\s+-?\\.?0009875\\s+\\.0001611\\s+-6\\.13\\s+0\\.000\\s+-?\\.?0013086\\s+-?\\.?0006664")

  # Example 2.
  expect_manual_output_match(res, "F\\(2, 72\\)\\s*=\\s*785\\.20")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*4\\.6823")
  expect_manual_output_match(res, "\\( 1\\)\\s+price - weight = 0")
  expect_manual_output_match(res, "\\( 2\\)\\s+- weight \\+ displacement = 0")
  expect_manual_output_match(res, "\\( 3\\)\\s+- weight \\+ length = 0")
  expect_manual_output_match(res, "\\( 4\\)\\s+gear_ratio \\+ foreign = 0")
  expect_manual_output_match(res, "\\( 5\\)\\s+gear_ratio - \\.05\\*_cons = 0")
  expect_manual_output_match(res, "price\\s+-?\\.?000923\\s+\\.0001534\\s+-6\\.02\\s+0\\.000\\s+-?\\.?0012288\\s+-?\\.?0006172")
  expect_manual_output_match(res, "weight\\s+-?\\.?000923\\s+\\.0001534\\s+-6\\.02\\s+0\\.000\\s+-?\\.?0012288\\s+-?\\.?0006172")
  expect_manual_output_match(res, "displacement\\s+-?\\.?000923\\s+\\.0001534\\s+-6\\.02\\s+0\\.000\\s+-?\\.?0012288\\s+-?\\.?0006172")
  expect_manual_output_match(res, "gear_ratio\\s+1\\.326114\\s+\\.0687589\\s+19\\.29\\s+0\\.000\\s+1\\.189046\\s+1\\.463183")
  expect_manual_output_match(res, "foreign\\s+-1\\.326114\\s+\\.0687589\\s+-19\\.29\\s+0\\.000\\s+-1\\.463183\\s+-1\\.189046")
  expect_manual_output_match(res, "length\\s+-?\\.?000923\\s+\\.0001534\\s+-6\\.02\\s+0\\.000\\s+-?\\.?0012288\\s+-?\\.?0006172")
  expect_manual_output_match(res, "_cons\\s+26\\.52229\\s+1\\.375178\\s+19\\.29\\s+0\\.000\\s+23\\.78092\\s+29\\.26365")
})

test_that("cnsreg: R oracle reproduces constrained least-squares estimates", {
  d <- manual_auto_df()
  y <- as.numeric(d$mpg)

  # Example 1: b_price = b_weight via reparameterization x = price + weight.
  f1 <- lm(y ~ I(as.numeric(d$price) + as.numeric(d$weight)))
  b <- unname(coef(f1))
  expect_equal(b, c(30.367177, -0.000987497), tolerance = 5e-5)
  expect_equal(summary(f1)$sigma, 4.721984, tolerance = 5e-5)
  expect_equal(unname(summary(f1)$fstatistic[["value"]]), 37.59, tolerance = 5e-3)

  # Example 2: five linear equality constraints on 7 parameters.
  X <- cbind(1, price = as.numeric(d$price), weight = as.numeric(d$weight),
             displacement = as.numeric(d$displacement),
             gear_ratio = as.numeric(d$gear_ratio),
             foreign = as.numeric(d$foreign),
             length = as.numeric(d$length))
  R <- rbind(
    c(0, 1, -1, 0, 0, 0, 0),
    c(0, 0, -1, 1, 0, 0, 0),
    c(0, 0, -1, 0, 0, 0, 1),
    c(0, 0, 0, 0, 1, 1, 0),
    c(-0.05, 0, 0, 0, 1, 0, 0)
  )
  sc <- sqrt(colSums(X^2))
  Xs <- sweep(X, 2, sc, "/")
  Rs <- R %*% diag(1 / sc)
  q <- qr(t(Rs))
  Z <- qr.Q(q, complete = TRUE)[, (nrow(Rs) + 1):ncol(Rs), drop = FALSE]
  fit <- lm.fit(Xs %*% Z, y)
  bs <- as.numeric(Z %*% fit$coefficients)
  bhat <- unname(bs / sc)
  expect_equal(bhat,
               c(26.522287, -0.000923, -0.000923, -0.000923,
                 1.326114, -1.326114, -0.000923), tolerance = 5e-5)
  expect_equal(sqrt(sum(fit$residuals^2) / (nrow(X) - ncol(Z))),
               4.682299, tolerance = 5e-5)
  expect_equal(max(abs(R %*% bhat)), 0, tolerance = 1e-10)
})
