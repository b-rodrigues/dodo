# Stata 19 Base Reference Manual — setrngstream
# https://www.stata.com/manuals/rsetrngstream.pdf
#
#   clear all
#   use "auto.dta"
#   set rng mt64s
#   set rngstream 1
#   set seed 12345
#   bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign
#   clear all
#   use "auto.dta"
#   set rng mt64s
#   set rngstream 2
#   set seed 12345
#   bootstrap, reps(100) saving(machine2, replace): regress mpg weight gear foreign
#   clear all
#   use machine1
#   append using machine2
#   bstat

test_that("setrngstream: manual example output", {
  res <- run_manual_example(
    c(
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign",
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 2",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine2, replace): regress mpg weight gear foreign",
      "clear all",
      "use machine1",
      "append using machine2",
      "bstat"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: point estimates match Stata exactly; bootstrap SE/Wald/CI vary with RNG stream.
  expect_manual_row_approx(res, "Wald\\s+chi2\\(3\\)\\s*=\\s*", c(191.66), rel_tol = 0.45, label = "stream1 wald")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.006139, 0.0005462), rel_tol = 0.25, tol = 0.001, label = "stream1 weight")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(3\\)\\s*=\\s*", c(121.48), rel_tol = 0.45, label = "stream2 wald")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.006139, 0.0005909), rel_tol = 0.25, tol = 0.001, label = "stream2 weight")
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*200")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.006139, 0.0005678), rel_tol = 0.25, tol = 0.001, label = "combined weight")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(1.457113, 1.266586), rel_tol = 0.25, tol = 0.05, label = "combined gear")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-2.221682, 1.187847), rel_tol = 0.25, tol = 0.05, label = "combined foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(36.10135, 4.562644), rel_tol = 0.25, tol = 0.05, label = "combined cons")
})
