# Stata 19 Survey Data Reference Manual — svy sdr
# https://www.stata.com/manuals/svysvysdr.pdf
#
# Example 1: ACS Texas 2007 PUMS SDR mean agep over(sex) on ss07ptx.dta,
# plus standalone sdr prefix with exp_list & fast R svrepdesign oracle.

test_that("svysdr manual 018: example 1 ss07ptx mean agep over(sex)", {
  res <- run_manual_example(
    c(
      'use "ss07ptx.dta", clear',
      'display "SVY_Q"',
      "svyset",
      'display "SDR_MEAN"',
      "svy, nodots: mean agep, over(sex)",
      'display "N=" e(N)',
      'display "POP=" %16.2f e(N_pop)',
      'display "REPS=" e(N_reps)',
      'display "VCE=" e(vce)'
    ),
    data = "ss07ptx"
  )
  expect_identical(res$status, 0L, info = res$output)

  sq <- manual_section(res, "SVY_Q", "SDR_MEAN")
  expect_manual_output_match(sq, "VCE:\\s+sdr")
  expect_manual_output_match(sq, "pwgtp1")

  sm <- manual_section(res, "SDR_MEAN")
  expect_manual_num_approx(sm, "N", 230817, tol = 0)
  expect_manual_num_approx(sm, "POP", 23904380, tol = 5)
  expect_manual_num_approx(sm, "REPS", 80, tol = 0)
  expect_manual_row_approx(sm, "^\\s*Male\\s+", c(33.24486, 0.0470986, 33.15255, 33.33717), tol = 1e-3)
  expect_manual_row_approx(sm, "^\\s*Female\\s+", c(35.23908, 0.0386393, 35.16335, 35.31481), tol = 1e-3)
})

test_that("svysdr manual 018: standalone sdr exp_list & R oracle on compact dataset", {
  set.seed(19)
  n <- 50
  x <- rnorm(n, 20, 4)
  y <- rnorm(n, 30, 5)
  w <- runif(n, 10, 50)
  R <- 16
  rw <- sapply(seq_len(R), function(r) w * pmax(0.1, 1 + rnorm(n, 0, 0.3)))
  df <- data.frame(x = x, y = y, w = w)
  for (r in seq_len(R)) df[[paste0("rw", r)]] <- rw[, r]

  des <- survey::svrepdesign(
    weights = ~w, repweights = rw,
    type = "other", scale = 4 / R, rscales = rep(1, R),
    data = df, mse = FALSE, combined.weights = TRUE
  )
  rm <- survey::svymean(~x + y, des)
  diff_est <- as.numeric(coef(rm)[2] - coef(rm)[1])
  vc <- vcov(rm)
  diff_se <- sqrt(as.numeric(vc[1, 1] + vc[2, 2] - 2 * vc[1, 2]))

  wd <- tempfile("dodo-sdr-exp-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(wd, "sdr_exp.dta"))
  script <- file.path(wd, "test.do")
  writeLines(c(
    'use "sdr_exp.dta", clear',
    "svyset [pw=w], sdrweight(rw1-rw16) vce(sdr)",
    "sdr diff=(_b[y]-_b[x]), nodots: mean x y",
    'display "DIFF_B=" %16.10g _b[diff]',
    'display "DIFF_SE=" %16.10g _se[diff]'
  ), script)
  res <- run_dodo(script = script, workdir = wd, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "DIFF_B", diff_est, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_SE", diff_se, tol = 1e-6)
})
