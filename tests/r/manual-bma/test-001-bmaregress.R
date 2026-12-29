# Stata 19 Bayesian Model Averaging Reference Manual — bmaregress
# https://www.stata.com/manuals/bmabmaregress.pdf
#
# Example 1: BMA linear regression (model enumeration)
#   use performance, clear
#   bmaregress rating complaints-advance
# The manual reports 30 observations, 6 predictors, 64 enumerated models,
# mean model size 1.699, mean sigma2 52.302, and the coefficient table below.

test_that("BMA manual 001 bmaregress: example 1 enumeration matches manual", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_N=" %16.12g e(N)',
      'display "E_P=" %16.12g e(p)',
      'display "E_G=" %16.12g e(g)',
      'display "E_SIGMA2=" %16.12g e(sigma2)',
      'display "E_SHRINKAGE=" %16.12g e(shrinkage)',
      "ereturn list",
      'display "REPLAY_BEGIN"',
      "bmaregress, noheader inputorder"
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+30")
  expect_manual_output_match(res, "Linear regression\\s+No\\. of predictors\\s+=\\s+6")
  expect_manual_output_match(res, "Model enumeration\\s+Groups\\s+=\\s+6")
  expect_manual_output_match(res, "Always\\s+=\\s+0")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+64")
  expect_manual_output_match(res, "For CPMP >= \\.9 =\\s+10")
  expect_manual_output_match(res, "Models: Beta-binomial\\(1, 1\\)")
  expect_manual_output_match(res, "Cons\\.: Noninformative")
  expect_manual_output_match(res, "Coef\\.: Zellner.s g")
  expect_manual_output_match(res, "g: Benchmark, g = 36")
  expect_manual_output_match(res, "Shrinkage, g/\\(1\\+g\\) = 0\\.9730")
  expect_manual_output_match(res, "sigma2: Noninformative")
  expect_manual_output_match(res, "Mean model size\\s+=\\s+1\\.699")
  expect_manual_output_match(res, "Mean sigma2\\s+=\\s+52\\.302")

  expect_manual_output_match(res, "complaints\\s+\\.7052859\\s+\\.1224289\\s+1\\s+\\.99973")
  expect_manual_output_match(res, "learning\\s+\\.0603014\\s+\\.1285281\\s+3\\s+\\.25249")
  expect_manual_output_match(res, "advance\\s+-\\.0167921\\s+\\.073883\\s+6\\s+\\.13148")
  expect_manual_output_match(res, "privileges\\s+-\\.0074174\\s+\\.0488635\\s+2\\s+\\.10998")
  expect_manual_output_match(res, "raises\\s+\\.0070789\\s+\\.0670475\\s+4\\s+\\.10642")
  expect_manual_output_match(res, "critical\\s+\\.0009713\\s+\\.0437848\\s+5\\s+\\.098534")
  expect_manual_output_match(res, "_cons\\s+14\\.8472\\s+7\\.874219\\s+0\\s+1")
  expect_manual_output_match(res, "Note: Coefficient posterior means and std\\. dev\\. estimated from 64 models\\.")
  expect_manual_output_match(res, "Note: Default priors are used for models and parameter g\\.")

  expect_equal(manual_tag(res, "E_CMD"), "bmaregress")
  expect_equal(manual_tag(res, "E_DEPVAR"), "rating")
  expect_equal(manual_num(res, "E_N"), 30)
  expect_equal(manual_num(res, "E_P"), 6)
  expect_equal(manual_num(res, "E_G"), 36)
  expect_manual_num_approx(res, "E_SIGMA2", 52.302, tol = 0.01)
  expect_manual_num_approx(res, "E_SHRINKAGE", 36 / 37, tol = 1e-4)

  expect_manual_output_match(res, "e\\(p_groups\\)\\s*=\\s*6")
  expect_manual_output_match(res, "e\\(p_always\\)\\s*=\\s*0")
  expect_manual_output_match(res, "e\\(k_models\\)\\s*=\\s*64")
  expect_manual_output_match(res, "e\\(k_models_cpmp\\)\\s*=\\s*10")
  expect_manual_output_match(res, "e\\(k_models_all\\)\\s*=\\s*64")
  expect_manual_output_match(res, "e\\(msize_mean\\)\\s*=\\s*1\\.6986")
  expect_manual_output_match(res, "e\\(msize_mean_prior\\)\\s*=\\s*3")
  expect_manual_output_match(res, "e\\(b_bma\\)\\s*:\\s*1\\s*x\\s*7")
  expect_manual_output_match(res, "e\\(pip\\)\\s*:\\s*1\\s*x\\s*7")
  expect_manual_output_match(res, "e\\(group\\)\\s*:")

  # Replay with noheader inputorder suppresses the header, keeps input order
  # (privileges before learning), and emits the coefficient table again.
  replay <- manual_section(res, "REPLAY_BEGIN")
  expect_true(length(replay$lines) > 0L, info = "Replay produced no output")
  expect_false(any(grepl("No\\. of obs", replay$lines, perl = TRUE)),
               info = "noheader replay unexpectedly printed the estimation header")
  expect_manual_output_match(replay, "complaints\\s+\\.7052859\\s+\\.1224289\\s+1\\s+\\.99973")
  expect_manual_output_match(replay, "privileges\\s+-\\.0074174\\s+\\.0488635\\s+2\\s+\\.10998")
  expect_manual_output_match(replay, "learning\\s+\\.0603014\\s+\\.1285281\\s+3\\s+\\.25249")
  priv_idx <- grep("^\\s*privileges\\s+", replay$lines)
  learn_idx <- grep("^\\s*learning\\s+", replay$lines)
  expect_true(length(priv_idx) == 1L && length(learn_idx) == 1L && priv_idx < learn_idx,
              info = "Replay did not display predictors in input order")
})
