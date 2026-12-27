# Stata 19 Base Reference Manual — estimates store
# https://www.stata.com/manuals/restimatesstore.pdf
#
# Remarks demonstrate storing a regression in memory, restoring it later, and
# managing the stored estimates:
#   regress mpg weight displ
#   estimates store myreg
#   regress mpg weight displ if foreign
#   estimates restore myreg
#   regress
#   estimates dir
#   estimates drop myreg
#   estimates clear

test_that("estimates store: manual store, restore, dir, drop, and clear behavior", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ",
      "estimates store myreg",
      "regress mpg weight displ if foreign",
      "estimates restore myreg",
      'display "===REPLAY_START==="',
      "regress",
      'display "===REPLAY_END==="',
      'display "RESTORED_N=" e(N)',
      'display "RESTORED_BWEIGHT=" _b[weight]',
      'display "RESTORED_BDISPL=" _b[displacement]',
      "estimates query",
      "estimates dir",
      'display "DIR1_NAMES=" r(names)',
      "estimates drop myreg",
      "estimates dir",
      'display "DIR2_NAMES=" r(names)',
      'display "ACTIVE_BWEIGHT=" _b[weight]',
      "estimates store m1",
      "estimates store m2",
      "estimates clear",
      "estimates dir",
      'display "DIR3_NAMES=" r(names)',
      'display "ACTIVE_AFTER_CLEAR_N=" e(N)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Verify `regress` replay after restore reproduces the stored mpg/weight/displ fit.
  # The manual omits the printed regress table, so compare against the R OLS oracle.
  s_idx <- grep("^===REPLAY_START===$", res$lines)
  e_idx <- grep("^===REPLAY_END===$", res$lines)
  expect_length(s_idx, 1L)
  expect_length(e_idx, 1L)
  expect_lt(s_idx[[1L]], e_idx[[1L]])
  replay_lines <- res$lines[seq.int(s_idx[[1L]] + 1L, e_idx[[1L]] - 1L)]
  replay_res <- list(lines = replay_lines, output = paste(replay_lines, collapse = "\n"))

  a <- as.data.frame(manual_auto_df())
  fit <- lm(mpg ~ weight + displacement, data = a)
  sfit <- summary(fit)
  cf <- coef(sfit)
  ci <- confint(fit)
  tss <- sum((a$mpg - mean(a$mpg))^2)
  rss <- sum(residuals(fit)^2)
  mss <- tss - rss
  df_m <- 2L
  df_r <- 71L
  f_stat <- unname(sfit$fstatistic["value"])

  expect_manual_output_match(replay_res, paste0("Number of obs\\s*=\\s*", nobs(fit)))
  expect_manual_output_match(
    replay_res,
    sprintf("F\\(\\s*%d,\\s*%d\\)\\s*=\\s*%.2f", df_m, df_r, f_stat)
  )
  expect_manual_output_match(replay_res, sprintf("R-squared\\s*=\\s*%.4f", sfit$r.squared))
  expect_manual_output_match(replay_res, sprintf("Adj R-squared\\s*=\\s*%.4f", sfit$adj.r.squared))
  expect_manual_row_approx(replay_res, "^\\s*Model\\s+", c(mss, df_m, mss / df_m), tol = 1e-3, rel_tol = 1e-5, label = "Model ANOVA")
  expect_manual_row_approx(replay_res, "^\\s*Residual\\s+", c(rss, df_r, rss / df_r), tol = 1e-3, rel_tol = 1e-5, label = "Residual ANOVA")
  expect_manual_row_approx(replay_res, "^\\s*Total\\s+", c(tss, df_m + df_r, tss / (df_m + df_r)), tol = 1e-3, rel_tol = 1e-5, label = "Total ANOVA")
  expect_manual_row_approx(replay_res, ".*Root MSE\\s*=\\s*", c(sfit$sigma), tol = 1e-3, label = "Root MSE")
  expect_manual_row_approx(
    replay_res, "^\\s*weight\\s+",
    c(cf["weight", 1], cf["weight", 2], cf["weight", 3], cf["weight", 4], ci["weight", 1], ci["weight", 2]),
    tol = c(1e-5, 1e-5, 0.005, 5e-4, 1e-5, 1e-5), label = "replay weight"
  )
  expect_manual_row_approx(
    replay_res, "^\\s*displacement\\s+",
    c(cf["displacement", 1], cf["displacement", 2], cf["displacement", 3], cf["displacement", 4], ci["displacement", 1], ci["displacement", 2]),
    tol = c(1e-5, 1e-5, 0.005, 5e-4, 1e-5, 1e-5), label = "replay displacement"
  )
  expect_manual_row_approx(
    replay_res, "^\\s*_cons\\s+",
    c(cf["(Intercept)", 1], cf["(Intercept)", 2], cf["(Intercept)", 3], cf["(Intercept)", 4], ci["(Intercept)", 1], ci["(Intercept)", 2]),
    tol = c(1e-4, 1e-4, 0.005, 5e-4, 1e-4, 1e-4), label = "replay _cons"
  )

  expect_equal(manual_num(res, "RESTORED_N"), 74)
  expect_equal(manual_num(res, "RESTORED_BWEIGHT"), -0.00656711, tolerance = 5e-8)
  expect_equal(manual_num(res, "RESTORED_BDISPL"), 0.00528078, tolerance = 5e-8)

  # estimates dir reports stored names in r(names).
  expect_identical(manual_tag(res, "DIR1_NAMES"), "myreg")
  expect_identical(manual_tag(res, "DIR2_NAMES"), "")

  # Dropping and clearing stored estimates must not disturb active estimates.
  expect_equal(manual_num(res, "ACTIVE_BWEIGHT"), -0.00656711, tolerance = 5e-8)
  expect_identical(manual_tag(res, "DIR3_NAMES"), "")
  expect_equal(manual_num(res, "ACTIVE_AFTER_CLEAR_N"), 74)
})

test_that("estimates store: R oracle confirms the stored and restored OLS fit", {
  a <- as.data.frame(manual_auto_df())
  fit <- lm(mpg ~ weight + displacement, data = a)
  expect_equal(unname(coef(fit)),
               c(40.084522, -0.00656711, 0.00528078), tolerance = 5e-5)
  expect_equal(nobs(fit), 74)
})
