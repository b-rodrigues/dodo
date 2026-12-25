# Stata 19 Base Reference Manual — brier
# https://www.stata.com/manuals/rbrier.pdf
#
# Example 1 uses the bball dataset (20 basketball games) with variables win and
# forecast probability for:
#   summarize win for
#   brier win for, group(5)
# Manual output includes mean outcome .6500, mean forecast .4785, correlation
# .5907, ROC area .8791 (p = .0030), Brier score .1828, Spiegelhalter z
# -.6339 (p = .7369), Sanders-modified Brier score .1861, Sanders resolution
# .1400, outcome index variance .2275, Murphy resolution .0875,
# reliability-in-the-small .0461, forecast variance .0438, excess forecast
# variance .0285, minimum forecast variance .0153, reliability-in-the-large
# .0294, and 2*forecast-outcome covariance .1179.

test_that("brier: manual example 1 summary and Brier decomposition output", {
  res <- run_manual_example(
    c(
      'use "bball.dta", clear',
      "summarize win for",
      "brier win for, group(5)"
    ),
    data = "bball"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "win\\s+20\\s+\\.65\\s+\\.4893605\\s+0\\s+1")
  expect_manual_output_match(res, "for\\s+20\\s+\\.4785\\s+\\.2147526\\s+\\.15\\s+\\.9")

  expect_manual_output_match(res, "Mean probability of outcome\\s+0\\.6500")
  expect_manual_output_match(res, "of forecast\\s+0\\.4785")
  expect_manual_output_match(res, "Correlation\\s+0\\.5907")
  expect_manual_output_match(res, "ROC area\\s+0\\.8791\\s+p = 0\\.0030")
  expect_manual_output_match(res, "Brier score\\s+0\\.1828")
  expect_manual_output_match(res, "Spiegelhalter[’']s z-statistic\\s+-0\\.6339\\s+p = 0\\.7369")
  expect_manual_output_match(res, "Sanders-modified Brier score\\s+0\\.1861")
  expect_manual_output_match(res, "Sanders resolution\\s+0\\.1400")
  expect_manual_output_match(res, "Outcome index variance\\s+0\\.2275")
  expect_manual_output_match(res, "Murphy resolution\\s+0\\.0875")
  expect_manual_output_match(res, "Reliability-in-the-small\\s+0\\.0461")
  expect_manual_output_match(res, "Forecast variance\\s+0\\.0438")
  expect_manual_output_match(res, "Excess forecast variance\\s+0\\.0285")
  expect_manual_output_match(res, "Minimum forecast variance\\s+0\\.0153")
  expect_manual_output_match(res, "Reliability-in-the-large\\s+0\\.0294")
  expect_manual_output_match(res, "2\\*Forecast-Outcome-Covar\\s+0\\.1179")
})

test_that("brier: R oracle reproduces the manual Brier decomposition statistics", {
  d <- haven::read_dta(manual_data_path("bball"))
  f <- as.numeric(d[["for"]])
  y <- as.numeric(d$win)
  o <- order(f)
  f <- f[o]
  y <- y[o]
  N <- length(y)

  expect_equal(mean(y), 0.65, tolerance = 1e-9)
  expect_equal(mean(f), 0.4785, tolerance = 1e-7)
  expect_equal(sd(y), 0.4893605, tolerance = 1e-6)
  expect_equal(sd(f), 0.2147526, tolerance = 1e-6)
  expect_equal(cor(y, f), 0.5907, tolerance = 5e-4)

  auc <- mean(outer(f[y == 1], f[y == 0], ">") +
                0.5 * outer(f[y == 1], f[y == 0], "=="))
  expect_equal(auc, 0.8791, tolerance = 5e-4)

  brier <- mean((y - f)^2)
  expect_equal(brier, 0.1828, tolerance = 5e-5)

  e_brier <- sum(f * (1 - f)) / N
  v_brier <- sum((1 - 2 * f)^2 * f * (1 - f)) / N^2
  z <- (brier - e_brier) / sqrt(v_brier)
  expect_equal(z, -0.6339, tolerance = 5e-4)
  expect_equal(pnorm(z, lower.tail = FALSE), 0.7369, tolerance = 5e-4)

  # xtile n(5) grouping of sorted forecasts (ties kept together) yields
  # group sizes 5, 3, 6, 2, 4.
  g <- rep(1:5, c(5, 3, 6, 2, 4))
  fk <- tapply(f, g, mean)
  dk <- tapply(y, g, mean)
  nk <- as.numeric(table(g))

  expect_equal(mean((y - fk[g])^2), 0.1861, tolerance = 5e-4)
  expect_equal(sum(nk * dk * (1 - dk)) / N, 0.1400, tolerance = 5e-4)
  expect_equal(sum(nk * (dk - mean(y))^2) / N, 0.0875, tolerance = 5e-4)
  expect_equal(sum(nk * (dk - fk)^2) / N, 0.0461, tolerance = 5e-4)

  outvar <- mean(y) * (1 - mean(y))
  fvar <- mean((f - mean(f))^2)
  f0 <- mean(f[y == 0])
  f1 <- mean(f[y == 1])
  # Minimum forecast variance uses p0 for outcomes 0 and p1 for outcomes 1,
  # where p0/p1 are the average forecasts in each outcome class.
  pmin <- ifelse(y == 0, f0, f1)
  minfvar <- mean((pmin - mean(f))^2)
  expect_equal(outvar, 0.2275, tolerance = 1e-12)
  expect_equal(fvar, 0.0438, tolerance = 5e-5)
  expect_equal(fvar - minfvar, 0.0285, tolerance = 5e-5)
  expect_equal(minfvar, 0.0153, tolerance = 5e-5)
  expect_equal((mean(f) - mean(y))^2, 0.0294, tolerance = 5e-5)
  expect_equal(2 * (f1 - f0) * mean(y) * (1 - mean(y)), 0.1179, tolerance = 5e-5)
})
