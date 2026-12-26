# Stata 19 Base Reference Manual — lv
# https://www.stata.com/manuals/rlv.pdf
#
# Covers every runnable offline example command line in the manual:
#   Example 1 (auto.dta, pp. 2–3):
#     use "auto.dta", clear
#     lv mpg
#     format mpg %9.2f
#     lv mpg
#   Example 2 (auto.dta, pp. 5–6):
#     lv mpg, generate
#     list _mid _spread _psigma _z2 in 1/12
#     scatter _mid _z2
#   Stored results (p. 6):
#     r(N), r(min), r(max), r(median),
#     r(l_F), r(u_F), r(l_E), r(u_E), r(l_D), r(u_D),
#     r(l_C), r(u_C), r(l_B), r(u_B), r(l_A), r(u_A),
#     and r(l_Z)..r(u_X) missing for N = 74

test_that("lv Ex 1a: default display and stored r() results (auto.dta, pp. 2, 6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "lv mpg",
      'display "R_N=" r(N)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_MED=" r(median)',
      'display "R_LF=" r(l_F)',
      'display "R_UF=" r(u_F)',
      'display "R_LE=" r(l_E)',
      'display "R_UE=" r(u_E)',
      'display "R_LD=" r(l_D)',
      'display "R_UD=" r(u_D)',
      'display "R_LC=" r(l_C)',
      'display "R_UC=" r(u_C)',
      'display "R_LB=" r(l_B)',
      'display "R_UB=" r(u_B)',
      'display "R_LA=" r(l_A)',
      'display "R_UA=" r(u_A)',
      'display "R_LZ=" r(l_Z)',
      'display "R_UZ=" r(u_Z)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header (p. 2)
  expect_manual_output_match(res, "#\\s+74\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "spread\\s+pseudosigma")
  expect_manual_output_match(res, "# below\\s+# above")

  # Every row (p. 2)
  expect_manual_row_approx(res, "^\\s*M\\s+", c(37.5, 20), tol = 0, label = "M")
  expect_manual_row_approx(res, "^\\s*F\\s+", c(19, 18, 21.5, 25, 7, 5.216359), tol = c(0, 0, 0, 0, 0, 5e-7), label = "F")
  expect_manual_row_approx(res, "^\\s*E\\s+", c(10, 15, 21.5, 28, 13, 5.771728), tol = c(0, 0, 0, 0, 0, 5e-7), label = "E")
  expect_manual_row_approx(res, "^\\s*D\\s+", c(5.5, 14, 22.25, 30.5, 16.5, 5.576303), tol = c(0, 0, 0, 0, 0, 5e-7), label = "D")
  expect_manual_row_approx(res, "^\\s*C\\s+", c(3, 14, 24.5, 35, 21, 5.831039), tol = c(0, 0, 0, 0, 0, 5e-7), label = "C")
  expect_manual_row_approx(res, "^\\s*B\\s+", c(2, 12, 23.5, 35, 23, 5.732448), tol = c(0, 0, 0, 0, 0, 5e-7), label = "B")
  expect_manual_row_approx(res, "^\\s*A\\s+", c(1.5, 12, 25, 38, 26, 6.040635), tol = c(0, 0, 0, 0, 0, 5e-7), label = "A")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(12, 26.5, 41, 29, 6.16562), tol = c(0, 0, 0, 0, 5e-6), label = "depth 1")

  # Fences (p. 2)
  expect_manual_row_approx(res, "^\\s*inner fence\\s+", c(7.5, 35.5, 0, 1), tol = 0, label = "inner fence")
  expect_manual_row_approx(res, "^\\s*outer fence\\s+", c(-3, 46, 0, 0), tol = 0, label = "outer fence")

  # Stored r() scalars (p. 6)
  expect_equal(manual_num(res, "R_N"), 74)
  expect_equal(manual_num(res, "R_MIN"), 12)
  expect_equal(manual_num(res, "R_MAX"), 41)
  expect_equal(manual_num(res, "R_MED"), 20)
  expect_equal(manual_num(res, "R_LF"), 18)
  expect_equal(manual_num(res, "R_UF"), 25)
  expect_equal(manual_num(res, "R_LE"), 15)
  expect_equal(manual_num(res, "R_UE"), 28)
  expect_equal(manual_num(res, "R_LD"), 14)
  expect_equal(manual_num(res, "R_UD"), 30.5)
  expect_equal(manual_num(res, "R_LC"), 14)
  expect_equal(manual_num(res, "R_UC"), 35)
  expect_equal(manual_num(res, "R_LB"), 12)
  expect_equal(manual_num(res, "R_UB"), 35)
  expect_equal(manual_num(res, "R_LA"), 12)
  expect_equal(manual_num(res, "R_UA"), 38)
  expect_identical(manual_tag(res, "R_LZ"), ".")
  expect_identical(manual_tag(res, "R_UZ"), ".")
})

test_that("lv Ex 1b: formatted %9.2f display (auto.dta, p. 3)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "format mpg %9.2f",
      "lv mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "#\\s+74\\s+Mileage \\(mpg\\)")
  expect_manual_output_match(res, "M\\s+37\\.5\\s+20\\.00\\s+spread\\s+pseudosigma")
  expect_manual_output_match(res, "F\\s+19\\s+18\\.00\\s+21\\.50\\s+25\\.00\\s+7\\.00\\s+5\\.22")
  expect_manual_output_match(res, "E\\s+10\\s+15\\.00\\s+21\\.50\\s+28\\.00\\s+13\\.00\\s+5\\.77")
  expect_manual_output_match(res, "D\\s+5\\.5\\s+14\\.00\\s+22\\.25\\s+30\\.50\\s+16\\.50\\s+5\\.58")
  expect_manual_output_match(res, "C\\s+3\\s+14\\.00\\s+24\\.50\\s+35\\.00\\s+21\\.00\\s+5\\.83")
  expect_manual_output_match(res, "B\\s+2\\s+12\\.00\\s+23\\.50\\s+35\\.00\\s+23\\.00\\s+5\\.73")
  expect_manual_output_match(res, "A\\s+1\\.5\\s+12\\.00\\s+25\\.00\\s+38\\.00\\s+26\\.00\\s+6\\.04")
  expect_manual_output_match(res, "^\\s*1\\s+12\\.00\\s+26\\.50\\s+41\\.00\\s+29\\.00\\s+6\\.17")
  expect_manual_output_match(res, "inner fence\\s+7\\.50\\s+35\\.50\\s+0\\s+1")
  expect_manual_output_match(res, "outer fence\\s+-3\\.00\\s+46\\.00\\s+0\\s+0")
})

test_that("lv Ex 2: generate option, list in 1/12, and scatter _mid _z2 (auto.dta, pp. 5–6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "lv mpg, generate",
      "list _mid _spread _psigma _z2 in 1/12",
      "count if !missing(_mid)",
      'display "MID_NONMISS=" r(N)',
      "count if !missing(_z2) in 12/74",
      'display "TAIL_Z2_NONMISS=" r(N)',
      "scatter _mid _z2",
      "graph export lv_mid_z2.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header and all 12 rows of list _mid _spread _psigma _z2 in 1/12 (p. 5)
  expect_manual_output_match(res, "_mid\\s+_spread\\s+_psigma\\s+_z2")
  expect_manual_output_match(res, "^\\s*1\\.\\s+20\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+", c(21.5, 7, 5.216359, 0.4501955), tol = c(0, 0, 5e-7, 5e-8), label = "obs 2")
  expect_manual_row_approx(res, "^\\s*3\\.\\s+", c(21.5, 13, 5.771728, 1.26828), tol = c(0, 0, 5e-7, 5e-6), label = "obs 3")
  expect_manual_row_approx(res, "^\\s*4\\.\\s+", c(22.25, 16.5, 5.576303, 2.188846), tol = c(0, 0, 5e-7, 5e-7), label = "obs 4")
  expect_manual_row_approx(res, "^\\s*5\\.\\s+", c(24.5, 21, 5.831039, 3.24255), tol = c(0, 0, 5e-7, 5e-6), label = "obs 5")
  expect_manual_row_approx(res, "^\\s*6\\.\\s+", c(23.5, 23, 5.732448, 4.024532), tol = c(0, 0, 5e-7, 5e-7), label = "obs 6")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+", c(25, 26, 6.040635, 4.631499), tol = c(0, 0, 5e-7, 5e-7), label = "obs 7")
  expect_manual_output_match(res, "^\\s*8\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "^\\s*9\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "^\\s*10\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(res, "^\\s*11\\.\\s+", c(26.5, 29, 6.16562, 5.53073), tol = c(0, 0, 5e-6, 5e-6), label = "obs 11")
  expect_manual_output_match(res, "^\\s*12\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")

  expect_equal(manual_num(res, "MID_NONMISS"), 8)
  expect_equal(manual_num(res, "TAIL_Z2_NONMISS"), 0)

  # scatter _mid _z2 (p. 5)
  expect_manual_plot_saved(res, "lv_mid_z2.svg")
})
