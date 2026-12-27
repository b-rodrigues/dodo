# Stata 19 Base Reference Manual — centile
# https://www.stata.com/manuals/rcentile.pdf
#
# Example 1 uses auto.dta:
#   format price %8.2fc
#   centile price, centile(5 50 95)
#   summarize price, detail
#   centile price, c(5 50 95) cci
#   centile price, c(5 50 95) normal
#   centile price, c(5 50 95) meansd
#   sktest price
#
# Manual default (Binom. interp.):
#   5:  3,727.75  [3,291.23, 3,914.16]
#   50: 5,006.50  [4,593.57, 5,717.90]
#   95: 13,498.00 [11,061.53, 15,865.30]
# Manual cci (Binomial exact):
#   5:  [3,291.00, 3,955.00]
#   50: [4,589.00, 5,719.00]
#   95: [10,372.00, 15,906.00]
# Manual normal (Normal, based on observed centiles):
#   5:  [3,211.19, 4,244.31]
#   50: [4,096.68, 5,916.32]
#   95: [5,426.81, 21,569.19]
# Manual meansd (Normal, based on mean and std. dev.):
#   5:  1,313.77 [278.93, 2,348.61]
#   50: 6,165.26 [5,493.24, 6,837.27]
#   95: 11,016.75 [9,981.90, 12,051.59]

test_that("centile: manual example 1 default, cci, normal, and meansd options", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "format price %8.2fc",
      "centile price, centile(5 50 95)",
      'display "D_N=" r(N)',
      'display "D_NCENT=" r(n_cent)',
      'display "D_C1=" r(c_1)',
      'display "D_C2=" r(c_2)',
      'display "D_C3=" r(c_3)',
      'display "D_LB1=" r(lb_1)',
      'display "D_UB1=" r(ub_1)',
      'display "D_LB2=" r(lb_2)',
      'display "D_UB2=" r(ub_2)',
      'display "D_LB3=" r(lb_3)',
      'display "D_UB3=" r(ub_3)',
      'display "D_CENT=" r(centiles)',
      "summarize price, detail",
      "centile price, c(5 50 95) cci",
      'display "C_LB1=" r(lb_1)',
      'display "C_UB1=" r(ub_1)',
      "centile price, c(5 50 95) normal",
      'display "N_LB1=" r(lb_1)',
      'display "N_UB1=" r(ub_1)',
      "centile price, c(5 50 95) meansd",
      'display "M_C1=" r(c_1)',
      'display "M_C2=" r(c_2)',
      'display "M_C3=" r(c_3)',
      'display "M_LB1=" r(lb_1)',
      'display "M_UB1=" r(ub_1)',
      'display "M_LB2=" r(lb_2)',
      'display "M_UB2=" r(ub_2)',
      'display "M_LB3=" r(lb_3)',
      'display "M_UB3=" r(ub_3)',
      "sktest price"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Default binomial-interpolated centiles.
  expect_manual_output_match(res, "Binom\\. interp\\.")
  expect_manual_output_match(res, "price\\s+74\\s+5\\s+3,727\\.75\\s+3,291\\.23\\s+3,914\\.16")
  expect_manual_output_match(res, "50\\s+5,006\\.50\\s+4,593\\.57\\s+5,717\\.90")
  expect_manual_output_match(res, "95\\s+13,498\\.00\\s+11,061\\.53\\s+15,865\\.30")

  # summarize price, detail (manual example 1 comparison table).
  expect_manual_output_match(res, "^\\s*Price\\s*$")
  expect_manual_output_match(res, "Percentiles\\s+Smallest")
  expect_manual_output_match(res, "1%\\s+3291\\s+3291")
  expect_manual_output_match(res, "5%\\s+3748\\s+3299")
  expect_manual_output_match(res, "10%\\s+3895\\s+3667\\s+Obs\\s+74")
  expect_manual_output_match(res, "25%\\s+4195\\s+3748\\s+Sum of wgt\\.\\s+74")
  expect_manual_output_match(res, "50%\\s+5006\\.5\\s+Mean\\s+6165\\.257")
  expect_manual_output_match(res, "Largest\\s+Std\\. dev\\.\\s+2949\\.496")
  expect_manual_output_match(res, "75%\\s+6342\\s+13466")
  expect_manual_output_match(res, "90%\\s+11385\\s+13594\\s+Variance\\s+8699526")
  expect_manual_output_match(res, "95%\\s+13466\\s+14500\\s+Skewness\\s+1\\.653434")
  expect_manual_output_match(res, "99%\\s+15906\\s+15906\\s+Kurtosis\\s+4\\.819188")

  # cci: binomial-exact confidence bounds.
  expect_manual_output_match(res, "Binomial exact")
  expect_manual_output_match(res, "5\\s+3,727\\.75\\s+3,291\\.00\\s+3,955\\.00")
  expect_manual_output_match(res, "50\\s+5,006\\.50\\s+4,589\\.00\\s+5,719\\.00")
  expect_manual_output_match(res, "95\\s+13,498\\.00\\s+10,372\\.00\\s+15,906\\.00")

  # normal option.
  expect_manual_output_match(res, "Normal, based on observed centiles")
  expect_manual_output_match(res, "5\\s+3,727\\.75\\s+3,211\\.19\\s+4,244\\.31")
  expect_manual_output_match(res, "50\\s+5,006\\.50\\s+4,096\\.68\\s+5,916\\.32")
  expect_manual_output_match(res, "95\\s+13,498\\.00\\s+5,426\\.81\\s+21,569\\.19")

  # meansd option.
  expect_manual_output_match(res, "Normal, based on mean and std\\. dev\\.")
  expect_manual_output_match(res, "5\\s+1,313\\.77\\s+278\\.93\\s+2,348\\.61")
  expect_manual_output_match(res, "50\\s+6,165\\.26\\s+5,493\\.24\\s+6,837\\.27")
  expect_manual_output_match(res, "95\\s+11,016\\.75\\s+9,981\\.90\\s+12,051\\.59")

  # sktest price (manual example 1 normality test).
  expect_manual_output_match(res, "Skewness and kurtosis tests for normality")
  expect_manual_output_match(res, "Joint test")
  expect_manual_output_match(
    res,
    "Variable\\s+Obs\\s+Pr\\(skewness\\)\\s+Pr\\(kurtosis\\)\\s+Adj chi2\\(2\\)\\s+Prob>chi2"
  )
  expect_manual_output_match(res, "price\\s+74\\s+0\\.0000\\s+0\\.0127\\s+21\\.77\\s+0\\.0000")

  # Stored results from the default call.
  expect_equal(manual_num(res, "D_N"), 74)
  expect_equal(manual_num(res, "D_NCENT"), 3)
  expect_equal(manual_num(res, "D_C1"), 3727.75, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_C2"), 5006.50, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_C3"), 13498.00, tolerance = 1e-6)
  expect_equal(manual_num(res, "D_LB1"), 3291.23, tolerance = 5e-3)
  expect_equal(manual_num(res, "D_UB1"), 3914.16, tolerance = 5e-3)
  expect_equal(manual_num(res, "D_LB2"), 4593.57, tolerance = 5e-3)
  expect_equal(manual_num(res, "D_UB2"), 5717.90, tolerance = 5e-3)
  expect_equal(manual_num(res, "D_LB3"), 11061.53, tolerance = 5e-3)
  expect_equal(manual_num(res, "D_UB3"), 15865.30, tolerance = 5e-3)
  expect_equal(manual_tag(res, "D_CENT"), "5 50 95")

  # Stored bounds for options.
  expect_equal(manual_num(res, "C_LB1"), 3291.00, tolerance = 5e-3)
  expect_equal(manual_num(res, "C_UB1"), 3955.00, tolerance = 5e-3)
  expect_equal(manual_num(res, "N_LB1"), 3211.19, tolerance = 5e-3)
  expect_equal(manual_num(res, "N_UB1"), 4244.31, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_C1"), 1313.77, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_C2"), 6165.26, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_C3"), 11016.75, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_LB1"), 278.93, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_UB1"), 2348.61, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_LB2"), 5493.24, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_UB2"), 6837.27, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_LB3"), 9981.90, tolerance = 5e-3)
  expect_equal(manual_num(res, "M_UB3"), 12051.59, tolerance = 5e-3)
})

test_that("centile: R oracle reproduces all manual example 1 options", {
  d <- manual_auto_df()
  x <- sort(as.numeric(d$price))
  n <- length(x)
  expect_equal(n, 74)

  centile_est <- function(q) {
    R <- (n + 1) * q / 100
    r <- floor(R)
    f <- R - r
    xr <- if (r == 0) x[1] else x[r]
    xr1 <- if (r + 1 > n) x[n] else x[r + 1]
    xr + f * (xr1 - xr)
  }

  centile_ci <- function(q, alpha = 0.025) {
    F <- pbinom(0:n, n, q / 100)
    # t: F_t <= alpha < F_{t+1}
    t <- max(which(F <= alpha)) - 1
    # u: 1 - F_u <= alpha < 1 - F_{u-1}
    u <- min(which(1 - F <= alpha)) - 1
    g <- (alpha - F[t + 1]) / (F[t + 2] - F[t + 1])
    h <- (alpha - 1 + F[u + 1]) / (F[u + 1] - F[u])
    xat <- function(i) {
      if (i <= 0) x[1] else if (i > n) x[n] else x[i]
    }
    list(
      lb = xat(t + 1) + g * (xat(t + 2) - xat(t + 1)),
      ub = xat(u + 1) - h * (xat(u + 1) - xat(u)),
      cci_lb = xat(t + 1),
      cci_ub = xat(u + 1)
    )
  }

  m <- mean(x)
  s <- sd(x)

  # Default centiles and interpolated binomial intervals.
  expect_equal(centile_est(5), 3727.75, tolerance = 1e-6)
  expect_equal(centile_est(50), 5006.50, tolerance = 1e-6)
  expect_equal(centile_est(95), 13498.00, tolerance = 1e-6)

  ci5 <- centile_ci(5)
  ci50 <- centile_ci(50)
  ci95 <- centile_ci(95)
  expect_equal(c(ci5$lb, ci5$ub), c(3291.23, 3914.16), tolerance = 5e-3)
  expect_equal(c(ci50$lb, ci50$ub), c(4593.57, 5717.90), tolerance = 5e-3)
  expect_equal(c(ci95$lb, ci95$ub), c(11061.53, 15865.30), tolerance = 5e-3)

  # Conservative binomial-exact bounds (cci).
  expect_equal(c(ci5$cci_lb, ci5$cci_ub), c(3291, 3955), tolerance = 1e-6)
  expect_equal(c(ci50$cci_lb, ci50$cci_ub), c(4589, 5719), tolerance = 1e-6)
  expect_equal(c(ci95$cci_lb, ci95$cci_ub), c(10372, 15906), tolerance = 1e-6)

  # Normal option: SE = sqrt(q(100-q)/n) / (100 * density(cq)).
  for (q in c(5, 50, 95)) {
    cq <- centile_est(q)
    se <- sqrt(q * (100 - q) / n) / (100 * dnorm(cq, m, s))
    z <- qnorm(0.975)
    # Values from manual normal rows.
    expected <- switch(
      as.character(q),
      "5" = c(3211.19, 4244.31),
      "50" = c(4096.68, 5916.32),
      "95" = c(5426.81, 21569.19)
    )
    expect_equal(c(cq - z * se, cq + z * se), expected, tolerance = 5e-2)
  }

  # meansd option: cq = mean + z_q * sd, SE = sd * sqrt(1/n + z_q^2/(2n-2)).
  for (q in c(5, 50, 95)) {
    zq <- qnorm(q / 100)
    cq <- m + zq * s
    se <- s * sqrt(1 / n + zq^2 / (2 * n - 2))
    z <- qnorm(0.975)
    expected <- switch(
      as.character(q),
      "5" = c(1313.77, 278.93, 2348.61),
      "50" = c(6165.26, 5493.24, 6837.27),
      "95" = c(11016.75, 9981.90, 12051.59)
    )
    expect_equal(c(cq, cq - z * se, cq + z * se), expected, tolerance = 5e-2)
  }
})
