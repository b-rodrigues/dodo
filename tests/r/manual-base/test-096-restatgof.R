# Stata 19 Base Reference Manual — estat gof
# https://www.stata.com/manuals/restatgof.pdf
#
# Examples 1 and 2 fit logistic models on lbw.dta and request the Pearson and
# Hosmer-Lemeshow goodness-of-fit tests, including the group table. Example 3
# adds a random split and lroc validation; the goodness-of-fit calculations are
# covered by the deterministic examples here.

test_that("estat gof: manual examples 1-2 Pearson and Hosmer-Lemeshow tests", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui",
      "estat gof",
      "estat gof, group(10)",
      "estat gof, group(10) table",
      "logistic low i.race smoke ui",
      "estat gof, table"
    ),
    data = "lbw"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: Pearson chi2 by covariate pattern.
  expect_manual_output_match(res, "Goodness-of-fit test after logistic model")
  expect_manual_output_match(res, "Variable: low")
  expect_manual_output_match(res, "Number of observations\\s+=\\s+189")
  expect_manual_output_match(res, "Number of covariate patterns\\s+=\\s+182")
  expect_manual_output_match(res, "Pearson chi2\\(173\\)\\s+=\\s+179\\.24")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.3567")

  # Example 1 continued: Hosmer-Lemeshow with 10 quantile groups and table.
  expect_manual_output_match(res, "note: obs collapsed on 10 quantiles of estimated probabilities\\.")
  expect_manual_output_match(res, "Number of observations\\s+=\\s+189")
  expect_manual_output_match(res, "Number of groups\\s+=\\s+10")
  expect_manual_output_match(res, "Hosmer- Lemeshow chi2\\(8\\)\\s+=\\s+9\\.65")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.2904")
  expect_manual_output_match(res, "Table collapsed on quantiles of estimated probabilities")
  expect_manual_output_match(res, "Group\\s+Prob\\s+Obs_1\\s+Exp_1\\s+Obs_0\\s+Exp_0\\s+Total")
  expect_manual_output_match(res, "1\\s+0\\.0827\\s+0\\s+1\\.2\\s+19\\s+17\\.8\\s+19")
  expect_manual_output_match(res, "2\\s+0\\.1276\\s+2\\s+2\\.0\\s+17\\s+17\\.0\\s+19")
  expect_manual_output_match(res, "5\\s+0\\.2792\\s+7\\s+4\\.9\\s+12\\s+14\\.1\\s+19")
  expect_manual_output_match(res, "10\\s+0\\.8391\\s+13\\s+12\\.8\\s+5\\s+5\\.2\\s+18")

  # Example 2: simpler model with 11 covariate patterns.
  expect_manual_output_match(res, "Number of covariate patterns\\s+=\\s+11")
  expect_manual_output_match(res, "Pearson chi2\\(6\\)\\s+=\\s+5\\.71")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.4569")
})

test_that("estat gof: R oracle reproduces Pearson, HL, and quantile grouping", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  d$race <- factor(as.integer(d$race), levels = 1:3,
                   labels = c("White", "Black", "Other"))
  fit <- glm(low ~ age + lwt + race + smoke + ptl + ht + ui,
             data = d, family = binomial())
  expect_equal(nobs(fit), 189)
  p <- fitted(fit)
  y <- as.numeric(d$low)

  patterns <- interaction(d[, c("age", "lwt", "race", "smoke", "ptl", "ht", "ui")],
                          drop = TRUE)
  m_j <- as.numeric(table(patterns))
  y_j <- as.numeric(tapply(y, patterns, sum))
  p_j <- as.numeric(tapply(p, patterns, mean))
  expect_equal(length(m_j), 182)
  pearson <- sum((y_j - m_j * p_j)^2 / (m_j * p_j * (1 - p_j)))
  k_params <- 9 # intercept + age + lwt + two race dummies + smoke + ptl + ht + ui
  expect_equal(pearson, 179.24, tolerance = 5e-3)
  expect_equal(pchisq(pearson, 182 - k_params, lower.tail = FALSE), 0.3567,
               tolerance = 5e-5)

  # Stata's 10 quantile groups: sorted probabilities split into equal-count
  # groups (19 each, last 18), with ties kept together.
  ord <- order(p)
  rank_group <- pmin(floor((seq_along(p) - 1) / length(p) * 10) + 1, 10)
  g <- integer(length(p))
  g[ord] <- rank_group
  g <- factor(g, levels = 1:10)
  n_g <- as.numeric(table(g))
  y_g <- as.numeric(tapply(y, g, sum))
  p_g <- as.numeric(tapply(p, g, mean))
  expect_equal(n_g, c(rep(19, 9), 18))
  expect_equal(round(as.numeric(tapply(p, g, max)), 4),
               c(0.0827, 0.1276, 0.2015, 0.2432, 0.2792,
                 0.3138, 0.3872, 0.4828, 0.5941, 0.8391))
  expect_equal(y_g, c(0, 2, 6, 1, 7, 7, 6, 7, 10, 13))
  hl <- sum((y_g - n_g * p_g)^2 / (n_g * p_g * (1 - p_g)))
  expect_equal(hl, 9.65, tolerance = 5e-3)
  expect_equal(pchisq(hl, 8, lower.tail = FALSE), 0.2904, tolerance = 5e-5)

  # Example 2: simpler model on the same data gives 11 covariate patterns.
  fit2 <- glm(low ~ race + smoke + ui, data = d, family = binomial())
  p2 <- fitted(fit2)
  pat2 <- interaction(d[, c("race", "smoke", "ui")], drop = TRUE)
  m2 <- as.numeric(table(pat2))
  y2 <- as.numeric(tapply(y, pat2, sum))
  p2_j <- as.numeric(tapply(p2, pat2, mean))
  expect_equal(length(m2), 11)
  pearson2 <- sum((y2 - m2 * p2_j)^2 / (m2 * p2_j * (1 - p2_j)))
  expect_equal(pearson2, 5.71, tolerance = 5e-3)
  expect_equal(pchisq(pearson2, 6, lower.tail = FALSE), 0.4569,
               tolerance = 5e-5)
})
