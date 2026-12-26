# Stata 19 Base Reference Manual — orthog
# https://www.stata.com/manuals/rorthog.pdf
#
# Covers every runnable offline example in the manual:
#   Example 1 (orthog, pp. 3-4):
#     use "auto.dta"
#     correlate length weight headroom trunk
#     regress price length weight headroom trunk
#     orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)
#     regress price olength oweight oheadroom otrunk
#     matrix b = e(b)*inv(R)'
#     matrix list b
#   Technical note (recovering trunk from R, p. 5):
#     matrix C = R[1...,"trunk"]'
#     matrix score double rtrunk = C
#     compare rtrunk trunk
#   Example 2 (orthpoly, pp. 5-6):
#     generate double w1 = weight
#     generate double w2 = w1*w1
#     generate double w3 = w2*w1
#     generate double w4 = w3*w1
#     correlate w1-w4
#     regress mpg w1-w4
#     orthpoly weight, generate(pw*) deg(4) poly(P)
#     regress mpg pw1-pw4
#     orthpoly weight, poly(P) deg(4)
#     matrix b = e(b)*P
#     matrix list b

test_that("orthog: manual example 1 correlate, regress, orthog, and matrix back-transform", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "correlate length weight headroom trunk",
      "regress price length weight headroom trunk",
      "orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)",
      "regress price olength oweight oheadroom otrunk",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_F=" e(F)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      "matrix b = e(b)*inv(R)'",
      "matrix list b",
      'save "orthog_out.dta", replace'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Correlation matrix (p. 3).
  expect_manual_output_match(res, "\\(obs=74\\)")
  expect_manual_row_approx(res, "^\\s*length\\b", c(1.0000), tol = 5e-5, label = "corr length")
  expect_manual_row_approx(res, "^\\s*weight\\b", c(0.9460, 1.0000), tol = 5e-5, label = "corr weight")
  expect_manual_row_approx(res, "^\\s*headroom\\b", c(0.5163, 0.4835, 1.0000), tol = 5e-5, label = "corr headroom")
  expect_manual_row_approx(res, "^\\s*trunk\\b", c(0.7266, 0.6722, 0.6620, 1.0000), tol = 5e-5, label = "corr trunk")

  # Original regression (p. 4).
  expect_manual_row_approx(res, "^\\s*Model\\b", c(236016580, 4, 59004145), tol = 1, label = "orig Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(399048816, 69, 5783316.17), tol = 1, label = "orig Residual")
  expect_manual_row_approx(res, "^\\s*Total\\b", c(635065396, 73, 8699525.97), tol = 1, label = "orig Total")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+74")
  expect_manual_output_match(res, "F\\(4, 69\\)\\s+=\\s+10\\.20")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3716")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.3352")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+2404\\.9")
  expect_manual_row_approx(res, "^\\s*length\\b", c(-101.7092, 42.12534, -2.41, 0.018, -185.747, -17.67147), tol = 5e-4, label = "orig length")
  expect_manual_row_approx(res, "^\\s*weight\\b", c(4.753066, 1.120054, 4.24, 0.000, 2.518619, 6.987512), tol = 5e-5, label = "orig weight")
  expect_manual_row_approx(res, "^\\s*headroom\\b", c(-711.5679, 445.0204, -1.60, 0.114, -1599.359, 176.2236), tol = 5e-3, label = "orig headroom")
  expect_manual_row_approx(res, "^\\s*trunk\\b", c(114.0859, 109.9488, 1.04, 0.303, -105.2559, 333.4277), tol = 5e-4, label = "orig trunk")
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(11488.47, 4543.902, 2.53, 0.014, 2423.638, 20553.31), tol = 0.05, label = "orig _cons")

  # Orthogonalized regression (p. 4).
  expect_manual_output_match(res, "olength\\s+1265\\.049\\s+279\\.5584\\s+4\\.53\\s+0\\.000\\s+707\\.3454\\s+1822\\.753")
  expect_manual_output_match(res, "oweight\\s+1175\\.765\\s+279\\.5584\\s+4\\.21\\s+0\\.000\\s+618\\.0617\\s+1733\\.469")
  expect_manual_output_match(res, "oheadroom\\s+-349\\.9916\\s+279\\.5584\\s+-1\\.25\\s+0\\.215\\s+-907\\.6955\\s+207\\.7122")
  expect_manual_output_match(res, "otrunk\\s+290\\.0776\\s+279\\.5584\\s+1\\.04\\s+0\\.303\\s+-267\\.6262\\s+847\\.7815")
  expect_manual_output_match(res, "_cons\\s+6165\\.257\\s+279\\.5584\\s+22\\.05\\s+0\\.000\\s+5607\\.553\\s+6722\\.961")
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_DFM"), 4)
  expect_equal(manual_num(res, "E_DFR"), 69)
  expect_equal(manual_num(res, "E_F"), 10.20, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2"), 0.3716, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.3352, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 2404.9, tolerance = 0.05)

  # Transformed coefficient vector b = e(b) * inv(R)' (p. 4).
  expect_manual_output_match(res, "b\\[1,5\\]")
  expect_manual_output_match(res, "length\\s+weight\\s+headroom\\s+trunk\\s+_cons")
  expect_manual_output_match(res, "y1\\s+-101\\.70924\\s+4\\.7530659\\s+-711\\.56789\\s+114\\.08591\\s+11488\\.475")

  # Verify Q'Q = N*I on saved dataset.
  out_path <- file.path(res$workdir, "orthog_out.dta")
  if (file.exists(out_path)) {
    od <- as.data.frame(haven::read_dta(out_path))
    Q <- cbind(od$olength, od$oweight, od$oheadroom, od$otrunk, 1)
    expect_equal(crossprod(Q), nrow(od) * diag(5), tolerance = 1e-10)
  }
})

test_that("orthog: technical note recovering trunk from R and orthogonal vars (p. 5)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)",
      'matrix C = R[1...,"trunk"]\'',
      "matrix score double rtrunk = C",
      'save "recover_out.dta", replace',
      "compare rtrunk trunk"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # matrix C + matrix score accurately recovers trunk from R and Q.
  out_path <- file.path(res$workdir, "recover_out.dta")
  expect_true(file.exists(out_path))
  if (file.exists(out_path)) {
    od <- as.data.frame(haven::read_dta(out_path))
    expect_equal(as.numeric(od$rtrunk), as.numeric(od$trunk), tolerance = 1e-10)
  }

  # compare rtrunk trunk table (p. 5).
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Jointly defined\\s+74")
  expect_manual_output_match(res, "Total\\s+74")
  expect_manual_output_match(res, "Difference")
})

test_that("orthog: manual example 2 orthpoly natural vs orthogonal polynomial regression (pp. 5-6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate double w1 = weight",
      "generate double w2 = w1*w1",
      "generate double w3 = w2*w1",
      "generate double w4 = w3*w1",
      "correlate w1-w4",
      "regress mpg w1-w4",
      'display "=== ORTHPOLY ==="',
      "orthpoly weight, generate(pw*) deg(4) poly(P)",
      "regress mpg pw1-pw4",
      "orthpoly weight, poly(P) deg(4)",
      "matrix b = e(b)*P",
      "matrix list b",
      'save "orthpoly_out.dta", replace'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Correlations among w1-w4 (p. 5).
  expect_manual_row_approx(res, "^\\s*w1\\b", c(1.0000), tol = 5e-5, label = "corr w1")
  expect_manual_row_approx(res, "^\\s*w2\\b", c(0.9915, 1.0000), tol = 5e-5, label = "corr w2")
  expect_manual_row_approx(res, "^\\s*w3\\b", c(0.9665, 0.9916, 1.0000), tol = 5e-5, label = "corr w3")
  expect_manual_row_approx(res, "^\\s*w4\\b", c(0.9279, 0.9679, 0.9922, 1.0000), tol = 5e-5, label = "corr w4")

  # Natural polynomial regression (p. 6).
  expect_manual_row_approx(res, "^\\s*Model\\b", c(1652.73666, 4, 413.184164), tol = 5e-4, label = "natpoly Model")
  expect_manual_row_approx(res, "^\\s*Residual\\b", c(790.722803, 69, 11.4597508), tol = 5e-4, label = "natpoly Residual")
  expect_manual_row_approx(res, "^\\s*Total\\b", c(2443.45946, 73, 33.4720474), tol = 5e-4, label = "natpoly Total")
  expect_manual_output_match(res, "F\\(4, 69\\)\\s+=\\s+36\\.06")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6764")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.6576")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+3\\.3852")
  expect_manual_row_approx(res, "^\\s*w1\\b", c(0.0289302, 0.1161939, 0.25, 0.804, -0.2028704, 0.2607307), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*w2\\b", c(-0.0000229, 0.0000566, -0.40, 0.687, -0.0001359, 0.0000901), tol = 5e-7)
  expect_manual_row_approx(res, "^\\s*w3\\b", c(5.74e-09, 1.19e-08, 0.48, 0.631, -1.80e-08, 2.95e-08), tol = 5e-11)
  expect_manual_row_approx(res, "^\\s*w4\\b", c(-4.86e-13, 9.14e-13, -0.53, 0.596, -2.31e-12, 1.34e-12), tol = 5e-15)
  expect_manual_row_approx(res, "^\\s*_cons\\b", c(23.94421, 86.60667, 0.28, 0.783, -148.8314, 196.7198), tol = 5e-4)

  # Orthogonal polynomial regression section only (p. 6).
  marker_idx <- which(grepl("=== ORTHPOLY ===", res$lines, fixed = TRUE))
  res_orth <- res
  res_orth$lines <- if (length(marker_idx) == 1L) res$lines[seq.int(marker_idx + 1L, length(res$lines))] else character()
  res_orth$output <- paste(res_orth$lines, collapse = "\n")

  expect_manual_row_approx(res_orth, "^\\s*pw1\\b", c(-4.638252, 0.3935245, -11.79, 0.000, -5.423312, -3.853192), tol = 5e-5)
  expect_manual_row_approx(res_orth, "^\\s*pw2\\b", c(0.8263545, 0.3935245, 2.10, 0.039, 0.0412947, 1.611414), tol = 5e-5)
  expect_manual_row_approx(res_orth, "^\\s*pw3\\b", c(-0.3068616, 0.3935245, -0.78, 0.438, -1.091921, 0.4781982), tol = 5e-5)
  expect_manual_row_approx(res_orth, "^\\s*pw4\\b", c(-0.209457, 0.3935245, -0.53, 0.596, -0.9945168, 0.5756028), tol = 5e-5)
  expect_manual_row_approx(res_orth, "^\\s*_cons\\b", c(21.2973, 0.3935245, 54.12, 0.000, 20.51224, 22.08236), tol = 5e-5)

  # Transformed coefficients b = e(b)*P (p. 6).
  expect_manual_output_match(res_orth, "b\\[1,5\\]")
  expect_manual_output_match(res_orth, "deg1\\s+deg2\\s+deg3\\s+deg4\\s+_cons")
  expect_manual_row_approx(res_orth, "^\\s*y1\\b", c(0.02893016, -0.00002291, 5.745e-09, -4.862e-13, 23.944212), rel_tol = 1e-3, tol = 1e-15, label = "orthpoly b=e(b)*P")

  out_path <- file.path(res$workdir, "orthpoly_out.dta")
  if (file.exists(out_path)) {
    od <- as.data.frame(haven::read_dta(out_path))
    Q <- cbind(od$pw1, od$pw2, od$pw3, od$pw4, 1)
    expect_equal(crossprod(Q), nrow(od) * diag(5), tolerance = 1e-9)
  }
})
