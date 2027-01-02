# Manual entry: https://www.stata.com/manuals/mimiestimateusing.pdf
# Worked examples from [MI] mi estimate using (Stata 19)

test_that("mi estimate using: saving(miest), ni(5), and transformation without refit", {
  res <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, saving(miest): regress price tax sqft age nfeatures ne custom corner",
    "display \"---NI5---\"",
    "mi estimate using miest, ni(5)",
    "display \"M5=\" e(M_mi)",
    "display \"F5=\" %8.2f e(F_mi)",
    "display \"DFR5=\" %8.2f e(df_r_mi)",
    "display \"---RATIO---\"",
    "mi estimate (ratio: _b[age]/_b[sqft]) using miest",
    "matrix BQ = e(b_Q_mi)",
    "matrix VQ = e(V_Q_mi)",
    "display \"RATIO=\" %10.5f BQ[1,1]",
    "display \"RSE=\" %10.6f sqrt(VQ[1,1])",
    "display \"---IMP---\"",
    "mi estimate using miest, imputations(1 2 3 4 5) nocoef",
    "display \"MI5=\" e(M_mi)"
  ), data = "mhouses1993s30")

  expect_equal(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "miest.ster")))

  s5 <- manual_section(res, "---NI5---", "---RATIO---")
  expect_manual_num_approx(s5, "M5", 5, tol = 0)
  expect_manual_num_approx(s5, "F5", 67.50, tol = 0.05)
  expect_manual_num_approx(s5, "DFR5", 103.9, tol = 0.15)
  expect_manual_row_approx(s5, "^\\s*tax\\s*\\|", c(0.6631356, 0.122443), tol = 1e-3)
  expect_manual_row_approx(s5, "^\\s*custom\\s*\\|", c(130.4925, 42.93286), tol = 1e-2)

  sr <- manual_section(res, "---RATIO---", "---IMP---")
  expect_manual_num_approx(sr, "RATIO", 1.44401, tol = 1e-3)
  expect_manual_num_approx(sr, "RSE", 8.217266, tol = 1e-2)

  si <- manual_section(res, "---IMP---")
  expect_manual_num_approx(si, "MI5", 5, tol = 0)
})
