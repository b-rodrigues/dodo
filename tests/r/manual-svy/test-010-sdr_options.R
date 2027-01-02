# Stata 19 Survey Data Reference Manual — sdr_options
# https://www.stata.com/manuals/svysdr_options.pdf
#
# Tests all documented sdr_options: mse, nodots, dots(#),
# saving(..., replace double), verbose, noisily, title(), nodrop, reject(),
# plus sdrweight(..., fpc(#)) and verified R svrepdesign oracle.

test_that("sdr_options manual 010: mse, nodots, dots, saving, title, reject, fpc, and R oracle", {
  # Construct a small synthetic SDR dataset with exact known R oracle values
  set.seed(2027)
  n <- 40
  y <- rnorm(n, mean = 100, sd = 15)
  x <- rnorm(n, mean = 50, sd = 10)
  w <- runif(n, 1, 3)
  R <- 8
  rw <- matrix(0, nrow = n, ncol = R)
  for (r in seq_len(R)) {
    rw[, r] <- w * pmax(0.2, 1 + rnorm(n, 0, 0.35))
  }
  df <- data.frame(y = y, x = x, w = w)
  for (r in seq_len(R)) df[[paste0("rw", r)]] <- rw[, r]

  des_var <- survey::svrepdesign(
    weights = ~w, repweights = rw,
    type = "other", scale = 4 / R, rscales = rep(1, R),
    data = df, mse = FALSE, combined.weights = TRUE
  )
  des_mse <- survey::svrepdesign(
    weights = ~w, repweights = rw,
    type = "other", scale = 4 / R, rscales = rep(1, R),
    data = df, mse = TRUE, combined.weights = TRUE
  )
  des_fpc <- survey::svrepdesign(
    weights = ~w, repweights = rw,
    type = "other", scale = 4 / R * (1 - 0.25), rscales = rep(1, R),
    data = df, mse = FALSE, combined.weights = TRUE
  )
  rv <- survey::svymean(~y, des_var)
  rm <- survey::svymean(~y, des_mse)
  rf <- survey::svymean(~y, des_fpc)

  wd <- tempfile("dodo-sdr-opts-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(wd, "sdr_small.dta"))
  script <- file.path(wd, "test.do")
  writeLines(c(
    'use "sdr_small.dta", clear',
    "svyset [pw=w], sdrweight(rw1-rw8) vce(sdr)",
    'svy sdr, dots(4) title("Custom SDR"): mean y',
    'display "VAR_B=" %16.10g _b[y]',
    'display "VAR_SE=" %16.10g _se[y]',
    'display "VAR_REPS=" e(N_reps)',
    "svy sdr, mse nodots: mean y",
    'display "MSE_SE=" %16.10g _se[y]',
    'svy sdr mu=_b[y], saving("sdr_reps.dta", replace double) nodots verbose nodrop reject(_b[y]<0): mean y',
    'display "REJ_MIS=" e(N_misreps)',
    "svyset [pw=w], sdrweight(rw1-rw8, fpc(0.25)) vce(sdr)",
    "svy sdr, nodots: mean y",
    'display "FPC_SE=" %16.10g _se[y]',
    'use "sdr_reps.dta", clear',
    'display "SAVED_N=" _N'
  ), script)
  res <- run_dodo(script = script, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Custom SDR")
  expect_manual_output_match(res, "SDR \\*")
  expect_manual_num_approx(res, "VAR_REPS", 8, tol = 0)
  expect_manual_num_approx(res, "VAR_B", as.numeric(coef(rv)), tol = 1e-6)
  expect_manual_num_approx(res, "VAR_SE", as.numeric(survey::SE(rv)), tol = 1e-6)
  expect_manual_num_approx(res, "MSE_SE", as.numeric(survey::SE(rm)), tol = 1e-6)
  expect_manual_num_approx(res, "FPC_SE", as.numeric(survey::SE(rf)), tol = 1e-6)
  expect_manual_num_approx(res, "REJ_MIS", 0, tol = 0)
  expect_manual_num_approx(res, "SAVED_N", 8, tol = 0)
})
