# Stata 19 Base Reference Manual — truncreg
# https://www.stata.com/manuals/rtruncreg.pdf
#
#   use "laborsub.dta"
#   describe
#   summarize, sep(0)
#   truncreg whrs kl6 k618 wa we, ll(0)
#   tobit whrs kl6 k618 wa we, ll(0)

test_that("truncreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"laborsub.dta\"",
      "describe",
      "summarize, sep(0)",
      "truncreg whrs kl6 k618 wa we, ll(0)",
      "tobit whrs kl6 k618 wa we, ll(0)"
    )
    , data = c("laborsub")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "lfp\\s+250\\s+\\.6\\s+\\.4908807\\s+0\\s+1")
  expect_manual_output_match(res, "whrs\\s+250\\s+799\\.84\\s+915\\.6035\\s+0\\s+4950")
  expect_manual_output_match(res, "kl6\\s+250\\s+\\.236\\s+\\.5112234\\s+0\\s+3")
  expect_manual_output_match(res, "k618\\s+250\\s+1\\.364\\s+1\\.370774\\s+0\\s+8")
  expect_manual_output_match(res, "\\(100 obs truncated\\)")
  expect_manual_output_match(res, "Truncated regression")
  expect_manual_output_match(res, "Limit: Lower =\\s*0\\s+Number of obs\\s*=\\s*150")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-1200\\.9157\\s+Prob > chi2\\s*=\\s*0\\.0395")
  # Approx: last-digit MLE rounding on truncreg/tobit vs Stata (<= 1e-3 coef/SE, exact z/p).
  expect_manual_row_approx(res, "^\\s*kl6\\s+", c(-803.0042, 321.3614, -2.50, 0.012), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*k618\\s+", c(-172.875, 88.72898, -1.95, 0.051), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*wa\\s+", c(-8.821123, 14.36848, -0.61, 0.539), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*we\\s+", c(16.52873, 46.50375, 0.36, 0.722), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1586.26, 912.355, 1.74, 0.082), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*/sigma\\s+", c(983.7262, 94.44303, 10.42, 0.000), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_output_match(res, "Tobit regression\\s+Number of obs\\s*=\\s*250")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-1367\\.0903\\s+Pseudo R2\\s*=\\s*0\\.0084")
  expect_manual_row_approx(res, "^\\s*kl6\\s+", c(-827.7655, 214.7521, -3.85, 0.000), tol = c(1e-3, 1e-3, 1e-3, 1e-4))
  expect_manual_row_approx(res, "var\\(e\\.whrs\\)\\s+", c(1715859, 216775.7), rel_tol = 1e-4)
})

