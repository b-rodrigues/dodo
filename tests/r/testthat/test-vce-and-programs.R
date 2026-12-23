test_that("regress vce(robust) (HC1) and vce(cluster var) (CR1) match exact sandwich SEs", {
  df <- data.frame(
    y = c(2.1, 4.3, 5.8, 8.9, 9.2, 12.7, 13.5, 16.4, 18.1, 21.0, 22.4, 25.9),
    x = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
    cl = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4)
  )

  fit <- lm(y ~ x, data = df)
  X <- model.matrix(fit)
  e <- residuals(fit)
  n <- nrow(X)
  k <- ncol(X)
  bread <- solve(t(X) %*% X)

  # Exact Stata HC1: (n / (n - k)) * bread %*% (t(X) %*% diag(e^2) %*% X) %*% bread
  meat_hc1 <- t(X) %*% (X * (e^2))
  V_hc1 <- (n / (n - k)) * bread %*% meat_hc1 %*% bread
  se_hc1_x <- sqrt(V_hc1["x", "x"])
  se_hc1_cons <- sqrt(V_hc1["(Intercept)", "(Intercept)"])

  # Exact Stata CR1: (G/(G-1)) * ((n-1)/(n-k)) * bread %*% sum_g(u_g u_g') %*% bread
  clusters <- unique(df$cl)
  G <- length(clusters)
  meat_cr1 <- matrix(0, nrow = k, ncol = k)
  for (g in clusters) {
    idx <- which(df$cl == g)
    ug <- colSums(X[idx, , drop = FALSE] * e[idx])
    meat_cr1 <- meat_cr1 + outer(ug, ug)
  }
  V_cr1 <- (G / (G - 1)) * ((n - 1) / (n - k)) * bread %*% meat_cr1 %*% bread
  se_cr1_x <- sqrt(V_cr1["x", "x"])
  se_cr1_cons <- sqrt(V_cr1["(Intercept)", "(Intercept)"])

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui regress y x, vce(robust)",
      sprintf("assert abs(_se[x] - %.15f) < 1e-10", se_hc1_x),
      sprintf("assert abs(_se[_cons] - %.15f) < 1e-10", se_hc1_cons),
      "qui regress y x, vce(cluster cl)",
      "assert e(N_clust) == 4",
      sprintf("assert abs(_se[x] - %.15f) < 1e-10", se_cr1_x),
      sprintf("assert abs(_se[_cons] - %.15f) < 1e-10", se_cr1_cons)
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("program define, args, return scalar/local, and program drop work", {
  df <- data.frame(x = c(10, 20, 30, 40))

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "capture program drop my_range",
      "program define my_range, rclass",
      "  args varname mult",
      "  qui summarize `varname'",
      "  return scalar span = (r(max) - r(min)) * `mult'",
      "  return local target `varname'",
      "end",
      "my_range x 2",
      "assert r(span) == 60",
      "display r(span)",
      "program drop my_range",
      "capture my_range x 2",
      "assert _rc != 0"
    ),
    input_df = df,
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), "60")
})
