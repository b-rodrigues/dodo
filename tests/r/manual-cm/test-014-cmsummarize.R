# Stata 19 Choice Models Reference Manual — cmsummarize
# https://www.stata.com/manuals/cmcmsummarize.pdf

test_that("CM manual 014 cmsummarize: example 1 cross-sectional", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "EX1_MEAN"',
      "cmsummarize income, choice(purchase)",
      'display "EX1_MULTI"',
      "cmsummarize gender income dealers, choice(purchase) statistics(N min mean max)"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_MEAN", "EX1_MULTI")
  expect_manual_output_match(s1, "Statistics by chosen alternatives \\(purchase = 1\\)")
  expect_manual_output_match(s1, "income is constant within case")
  expect_manual_row_approx(s1, "^\\s*American\\s+", 40.52394, tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*Japanese\\s+", 43.15127, tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*European\\s+", 45.80462, tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*Korean\\s+", 35.585, tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*Total\\s+", 42.05429, tol = 1e-4)

  s2 <- manual_section(res, "EX1_MULTI")
  expect_manual_output_match(s2, "variables constant within case:")
  expect_manual_output_match(s2, "Summary statistics: N, Min, Mean, Max")
  expect_manual_row_approx(s2, "^\\s*American\\s+", c(376, 376, 376), tol = 0)
  expect_manual_output_match(s2, "\\.7446809\\s+40\\.52394\\s+8\\.143617")
  expect_manual_row_approx(s2, "^\\s*Japanese\\s+", c(316, 316, 316), tol = 0)
  expect_manual_output_match(s2, "\\.6518987\\s+43\\.15127\\s+6\\.25")
  expect_manual_row_approx(s2, "^\\s*European\\s+", c(130, 130, 130), tol = 0)
  expect_manual_output_match(s2, "\\.8307692\\s+45\\.80462\\s+3\\.630769")
  expect_manual_row_approx(s2, "^\\s*Korean\\s+", c(40, 40, 40), tol = 0)
  expect_manual_output_match(s2, "\\.8\\s+35\\.585\\s+2\\.425")
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(862, 862, 862), tol = 0)
  expect_manual_output_match(s2, "\\.7262181\\s+42\\.05429\\s+6\\.50348")
})

test_that("CM manual 014 cmsummarize: example 2 panel choice data", {
  res <- run_manual_example(
    c(
      'use "transport.dta", clear',
      "cmset id t alt",
      'display "EX2_TIME"',
      "cmsummarize trtime, choice(choice) statistics(median) format(%6.4f) time",
      'display "EX2_AGG"',
      "cmsummarize trtime, choice(choice) statistics(N min median max) format(%6.0g)"
    ),
    data = "transport"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "EX2_TIME", "EX2_AGG")
  expect_manual_output_match(st, "time t = 1")
  expect_manual_output_match(st, "time t = 2")
  expect_manual_output_match(st, "time t = 3")
  expect_manual_row_approx(st, "^\\s*Car\\s+", 0.1764, tol = 1e-4)
  expect_manual_row_approx(st, "^\\s*Public\\s+", 0.4195, tol = 1e-4)
  expect_manual_row_approx(st, "^\\s*Bicycle\\s+", 0.5884, tol = 1e-4)
  expect_manual_row_approx(st, "^\\s*Walk\\s+", 0.8054, tol = 1e-4)
  expect_manual_row_approx(st, "^\\s*Total\\s+", 0.2316, tol = 1e-4)
  expect_manual_output_match(st, "0\\.1731")
  expect_manual_output_match(st, "0\\.1842")
  expect_manual_output_match(st, "0\\.2006")

  sa <- manual_section(res, "EX2_AGG")
  expect_manual_row_approx(sa, "^\\s*Car\\s+", c(981, 0.1, 0.1789, 0.2499), tol = 1e-3)
  expect_manual_row_approx(sa, "^\\s*Public\\s+", c(256, 0.1016, 0.4171, 0.7024), tol = 1e-3)
  expect_manual_row_approx(sa, "^\\s*Bicycle\\s+", c(145, 0.102, 0.573, 1.292), tol = 1e-3)
  expect_manual_row_approx(sa, "^\\s*Walk\\s+", c(118, 0.1019, 0.8126, 1.993), tol = 1e-3)
  expect_manual_row_approx(sa, "^\\s*Total\\s+", c(1500, 0.1, 0.2055, 1.993), tol = 1e-3)
})
