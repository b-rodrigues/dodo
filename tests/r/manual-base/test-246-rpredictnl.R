# Stata 19 Base Reference Manual — predictnl
# https://www.stata.com/manuals/rpredictnl.pdf
#
# All offline examples from the manual:
#   1. Nonlinear transformations and standard errors (lbw.dta, probit)
#   2. Using xb() and predict() + technical notes (lbw.dta, probit)
#   3. Multiple-equation (ME) estimators (sysdsn1.dta, mlogit)
#   4. Test statistics and p-values (sysdsn1.dta, wald() and p())
#   5. Manipulability (sysdsn1.dta, risk difference vs relative risk Wald tests)
#   6. Confidence intervals (sysdsn1.dta, ci())

lbw_expected_rows <- list(
  list(row = 180L, phat = 0.2363556, se = 0.042707,  lwt = 120, smoke = "Nonsmoker", ptl = 0, ht = 0),
  list(row = 181L, phat = 0.6577712, se = 0.1580714, lwt = 154, smoke = "Nonsmoker", ptl = 1, ht = 1),
  list(row = 182L, phat = 0.2793261, se = 0.0519958, lwt = 106, smoke = "Nonsmoker", ptl = 0, ht = 0),
  list(row = 183L, phat = 0.1502118, se = 0.0676339, lwt = 190, smoke = "Smoker",    ptl = 0, ht = 0),
  list(row = 184L, phat = 0.5702871, se = 0.0819911, lwt = 101, smoke = "Smoker",    ptl = 1, ht = 0),
  list(row = 185L, phat = 0.4477045, se = 0.079889,  lwt = 95,  smoke = "Smoker",    ptl = 0, ht = 0),
  list(row = 186L, phat = 0.2988379, se = 0.0576306, lwt = 100, smoke = "Nonsmoker", ptl = 0, ht = 0),
  list(row = 187L, phat = 0.4514706, se = 0.080815,  lwt = 94,  smoke = "Smoker",    ptl = 0, ht = 0),
  list(row = 188L, phat = 0.5615571, se = 0.1551051, lwt = 142, smoke = "Nonsmoker", ptl = 0, ht = 1),
  list(row = 189L, phat = 0.7316517, se = 0.1361469, lwt = 130, smoke = "Smoker",    ptl = 0, ht = 1)
)

expect_lbw_block <- function(block, label) {
  for (r in lbw_expected_rows) {
    expect_manual_row_approx(
      block,
      sprintf("^\\s*%d\\.\\s+", r$row),
      c(r$phat, r$se, r$lwt),
      tol = 5e-7,
      label = sprintf("%s row %d", label, r$row)
    )
    expect_manual_output_match(
      block,
      sprintf("^\\s*%d\\.\\s+.*\\b%s\\s+%d\\s+%d\\s*$", r$row, r$smoke, r$ptl, r$ht)
    )
  }
}

test_that("predictnl: lbw probit with explicit _b[], xb(), predict(), and technical notes", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "probit low lwt smoke ptl ht",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      "predictnl phat = normal(_b[_cons] + _b[ht]*ht + _b[ptl]*ptl + _b[smoke]*smoke + _b[lwt]*lwt), se(phat_se)",
      'display "=== BLOCK1 ==="',
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "drop phat phat_se",
      "predictnl phat = norm(xb()), se(phat_se)",
      'display "=== BLOCK2 ==="',
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "drop phat phat_se",
      "predictnl phat = predict(p), se(phat_se)",
      'display "=== BLOCK3 ==="',
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "drop phat phat_se",
      "predictnl phat = predict(), se(phat_se)",
      'display "=== BLOCK4 ==="',
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "drop phat phat_se",
      "predictnl phat = normal(invnormal(predict()) + predict(xb)/xb() - 1), se(phat_se)",
      'display "=== BLOCK5 ==="',
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "predict xbeta, xb",
      "predict stdpvar, stdp",
      "predictnl phat_fixed = normal(xbeta), se(phat_fixed_se)",
      "predictnl xbvar2 = xb(), se(stdpvar2)",
      "generate double d_fixed = abs(phat_fixed - phat)",
      "generate double d_xb = abs(xbvar2 - xbeta)",
      "generate double d_stdp = abs(stdpvar2 - stdpvar)",
      "quietly summarize d_fixed",
      'display "MAX_D_FIXED=" r(max)',
      "quietly summarize phat_fixed_se",
      'display "MAX_FIXED_SE=" r(max)',
      "quietly summarize d_xb",
      'display "MAX_D_XB=" r(max)',
      "quietly summarize d_stdp",
      'display "MAX_D_STDP=" r(max)'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # probit header, stored results, and coefficients (manual p. 5).
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "LR\\s+chi2\\(4\\)\\s+=\\s+21\\.31")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0003")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-106\\.67851")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0908")
  expect_equal(manual_num(res, "E_N"), 189)
  expect_equal(manual_num(res, "E_LL"), -106.67851, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_CHI2"), 21.31, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.0908, tolerance = 5e-5)

  expect_manual_row_approx(res, "^\\s*lwt\\s+", c(-0.0095164, 0.0036875, -2.58, 0.010, -0.0167438, -0.0022891), tol = 5e-7, label = "probit lwt")
  expect_manual_row_approx(res, "^\\s*smoke\\s+", c(0.3487004, 0.2041772, 1.71, 0.088, -0.0514794, 0.7488803), tol = 5e-7, label = "probit smoke")
  expect_manual_row_approx(res, "^\\s*ptl\\s+", c(0.365667, 0.1921201, 1.90, 0.057, -0.0108815, 0.7422154), tol = 5e-7, label = "probit ptl")
  expect_manual_row_approx(res, "^\\s*ht\\s+", c(1.082355, 0.410673, 2.64, 0.008, 0.2774503, 1.887259), tol = 5e-6, label = "probit ht")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.4238985, 0.4823224, 0.88, 0.379, -0.5214361, 1.369233), tol = 5e-7, label = "probit _cons")

  # All five predictnl variants must match all 10 rows (180..189).
  m <- grep("^=== BLOCK[1-5] ===$", res$lines)
  expect_length(m, 5L)
  end_idx <- grep("^MAX_D_FIXED=", res$lines)[1]
  bounds <- c(m, end_idx)
  for (i in seq_len(5L)) {
    block <- list(lines = res$lines[seq.int(bounds[i] + 1L, bounds[i + 1L] - 1L)], output = res$output)
    expect_lbw_block(block, paste0("block", i))
  }

  # Technical notes (manual pp. 6-8).
  expect_equal(manual_num(res, "MAX_D_FIXED"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "MAX_FIXED_SE"), 0, tolerance = 1e-12)
  expect_equal(manual_num(res, "MAX_D_XB"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "MAX_D_STDP"), 0, tolerance = 1e-6)
})

test_that("predictnl: mlogit relative risk with xb(Prepaid), xb(#1), and predict(outcome())", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite i.site, nolog",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2P=" e(r2_p)',
      "predictnl RRppaid = exp(xb(Prepaid)), se(SERRppaid)",
      'display "=== XB_NAME ==="',
      "list RRppaid SERRppaid age male nonwhite site in 1/10",
      "drop RRppaid SERRppaid",
      "predictnl RRppaid = exp(xb(#1)), se(SERRppaid)",
      'display "=== XB_NUM ==="',
      "list RRppaid SERRppaid age male nonwhite site in 1/10",
      "drop RRppaid SERRppaid",
      "predictnl RRppaid = predict(outcome(Prepaid))/predict(outcome(Indemnity)), se(SERRppaid)",
      'display "=== PRED_RATIO ==="',
      "list RRppaid SERRppaid age male nonwhite site in 1/10"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # mlogit header and stored results (manual p. 8).
  expect_manual_output_match(res, "Multinomial logistic regression\\s+Number\\s+of\\s+obs\\s+=\\s+615")
  expect_manual_output_match(res, "LR\\s+chi2\\(10\\)\\s+=\\s+42\\.99")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-534\\.36165")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0387")
  expect_equal(manual_num(res, "E_N"), 615)
  expect_equal(manual_num(res, "E_LL"), -534.36165, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_CHI2"), 42.99, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_R2P"), 0.0387, tolerance = 5e-5)

  # Split Prepaid and Uninsure sections of the mlogit table (manual p. 8).
  pre_idx <- grep("^\\s*Prepaid\\s*$", res$lines)[1]
  uni_idx <- grep("^\\s*Uninsure\\s*$", res$lines)[1]
  ml_end <- grep("^E_N=", res$lines)[1]
  expect_true(!is.na(pre_idx) && !is.na(uni_idx) && pre_idx < uni_idx)
  pre_blk <- list(lines = res$lines[seq.int(pre_idx + 1L, uni_idx - 1L)], output = res$output)
  uni_blk <- list(lines = res$lines[seq.int(uni_idx + 1L, ml_end - 1L)], output = res$output)

  expect_manual_row_approx(pre_blk, "^\\s*age\\s+",      c(-0.011745,  0.0061946, -1.90, 0.058, -0.0238862,  0.0003962), tol = 5e-7, label = "Prepaid age")
  expect_manual_row_approx(pre_blk, "^\\s*male\\s+",     c( 0.5616934, 0.2027465,  2.77, 0.006,  0.1643175,  0.9590693), tol = 5e-7, label = "Prepaid male")
  expect_manual_row_approx(pre_blk, "^\\s*nonwhite\\s+", c( 0.9747768, 0.2363213,  4.12, 0.000,  0.5115955,  1.437958),  tol = 5e-6, label = "Prepaid nonwhite")
  expect_manual_row_approx(pre_blk, "^\\s*2\\s+",        c( 0.1130359, 0.2101903,  0.54, 0.591, -0.2989296,  0.5250013), tol = 5e-7, label = "Prepaid 2.site")
  expect_manual_row_approx(pre_blk, "^\\s*3\\s+",        c(-0.5879879, 0.2279351, -2.58, 0.010, -1.034733,  -0.1412433), tol = 5e-6, label = "Prepaid 3.site")
  expect_manual_row_approx(pre_blk, "^\\s*_cons\\s+",    c( 0.2697127, 0.3284422,  0.82, 0.412, -0.3740222,  0.9134476), tol = 5e-7, label = "Prepaid _cons")

  expect_manual_row_approx(uni_blk, "^\\s*age\\s+",      c(-0.0077961, 0.0114418, -0.68, 0.496, -0.0302217,  0.0146294), tol = 5e-7, label = "Uninsure age")
  expect_manual_row_approx(uni_blk, "^\\s*male\\s+",     c( 0.4518496, 0.3674867,  1.23, 0.219, -0.268411,   1.17211),   tol = 5e-5, label = "Uninsure male")
  expect_manual_row_approx(uni_blk, "^\\s*nonwhite\\s+", c( 0.2170589, 0.4256361,  0.51, 0.610, -0.6171725,  1.05129),   tol = 5e-5, label = "Uninsure nonwhite")
  expect_manual_row_approx(uni_blk, "^\\s*2\\s+",        c(-1.211563,  0.4705127, -2.57, 0.010, -2.133751,  -0.2893747), tol = 5e-6, label = "Uninsure 2.site")
  expect_manual_row_approx(uni_blk, "^\\s*3\\s+",        c(-0.2078123, 0.3662926, -0.57, 0.570, -0.9257327,  0.510108),  tol = 5e-6, label = "Uninsure 3.site")
  expect_manual_row_approx(uni_blk, "^\\s*_cons\\s+",    c(-1.286943,  0.5923219, -2.17, 0.030, -2.447872,  -0.1260134), tol = 5e-6, label = "Uninsure _cons")

  # Expected rows 1..10 for RRppaid, SERRppaid, age, male, nonwhite, site (manual p. 9).
  rr_rows <- list(
    c(1,  0.6168578, 0.1503759, 73.722107, 0, 0, 2),
    c(2,  1.056658,  0.1790703, 27.89595,  0, 0, 2),
    c(3,  0.8426442, 0.1511281, 37.541397, 0, 0, 1),
    c(4,  1.460581,  0.3671465, 23.641327, 0, 1, 3),
    c(5,  0.9115747, 0.1324168, 40.470901, 0, 0, 2),
    c(6,  1.034701,  0.1696923, 29.683777, 0, 0, 2),
    c(7,  0.9223664, 0.1344981, 39.468857, 0, 0, 2),
    c(8,  1.678312,  0.4216626, 26.702255, 1, 0, 1),
    c(9,  0.9188519, 0.2256017, 63.101974, 0, 1, 3),
    c(10, 0.5766296, 0.1334877, 69.839828, 0, 0, 1)
  )

  b1 <- grep("^=== XB_NAME ===$", res$lines)[1]
  b2 <- grep("^=== XB_NUM ===$", res$lines)[1]
  b3 <- grep("^=== PRED_RATIO ===$", res$lines)[1]
  blocks <- list(
    xb_name    = list(lines = res$lines[seq.int(b1 + 1L, b2 - 1L)], output = res$output),
    xb_num     = list(lines = res$lines[seq.int(b2 + 1L, b3 - 1L)], output = res$output),
    pred_ratio = list(lines = res$lines[seq.int(b3 + 1L, length(res$lines))], output = res$output)
  )

  for (nm in names(blocks)) {
    for (r in rr_rows) {
      expect_manual_row_approx(
        blocks[[nm]],
        sprintf("^\\s*%d\\.\\s+", as.integer(r[1])),
        r[-1],
        tol = 5e-6,
        label = sprintf("%s row %d", nm, as.integer(r[1]))
      )
    }
  }

  # Manual p. 9 notes missing value generated for observation with missing age.
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
})

test_that("predictnl: mlogit wald() and p() for relative risk minus 1", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age male nonwhite i.site, nolog",
      "predictnl RRm1 = exp(xb(Prepaid)) - 1, wald(W_RRm1) p(sig_RRm1)",
      "list RRm1 W_RRm1 sig_RRm1 age male nonwhite in 1/10"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
  expect_manual_output_match(res, "note: p-values are with respect to the chi-squared\\(1\\) distribution\\.")

  # Manual p. 10.
  rows <- list(
    c(1,  -0.3831422, 6.491778,  0.0108375, 73.722107, 0, 0),
    c(2,   0.0566578, 0.100109,  0.7516989, 27.89595,  0, 0),
    c(3,  -0.1573559, 1.084116,  0.2977787, 37.541397, 0, 0),
    c(4,   0.4605812, 1.573743,  0.2096643, 23.641327, 0, 1),
    c(5,  -0.0884253, 0.4459299, 0.5042742, 40.470901, 0, 0),
    c(6,   0.0347015, 0.0418188, 0.8379655, 29.683777, 0, 0),
    c(7,  -0.0776336, 0.3331707, 0.563798,  39.468857, 0, 0),
    c(8,   0.6783119, 2.587788,  0.1076906, 26.702255, 1, 0),
    c(9,  -0.0811482, 0.1293816, 0.719074,  63.101974, 0, 1),
    c(10, -0.4233705, 10.05909,  0.001516,  69.839828, 0, 0)
  )
  for (r in rows) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\.\\s+", as.integer(r[1])),
      r[-1],
      tol = 5e-5,
      label = sprintf("RRm1 row %d", as.integer(r[1]))
    )
  }
})

test_that("predictnl: mlogit manipulability (RD vs RRm1 Wald tests)", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age male nonwhite i.site, nolog",
      "predictnl RRm1 = exp(xb(Prepaid)) - 1, wald(W_RRm1) p(sig_RRm1)",
      "predictnl RD = predict(outcome(Prepaid)) - predict(outcome(Indemnity)), wald(W_RD) p(sig_RD)",
      "list RD W_RD sig_RD RRm1 W_RRm1 sig_RRm1 in 1/10"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
  expect_manual_output_match(res, "note: p-values are with respect to the chi-squared\\(1\\) distribution\\.")

  # Manual p. 11.
  rows <- list(
    c(1,  -0.2303744, 4.230243,  0.0397097, -0.3831422, 6.491778,  0.0108375),
    c(2,   0.0266902, 0.1058542, 0.7449144,  0.0566578, 0.100109,  0.7516989),
    c(3,  -0.0768078, 0.9187646, 0.3377995, -0.1573559, 1.084116,  0.2977787),
    c(4,   0.1710702, 2.366535,  0.1239619,  0.4605812, 1.573743,  0.2096643),
    c(5,  -0.0448509, 0.4072922, 0.5233471, -0.0884253, 0.4459299, 0.5042742),
    c(6,   0.0165251, 0.0432816, 0.835196,   0.0347015, 0.0418188, 0.8379655),
    c(7,  -0.0391535, 0.3077611, 0.5790573, -0.0776336, 0.3331707, 0.563798),
    c(8,   0.22382,   4.539085,  0.0331293,  0.6783119, 2.587788,  0.1076906),
    c(9,  -0.0388409, 0.1190183, 0.7301016, -0.0811482, 0.1293816, 0.719074),
    c(10, -0.2437626, 6.151558,  0.0131296, -0.4233705, 10.05909,  0.001516)
  )
  for (r in rows) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\.\\s+", as.integer(r[1])),
      r[-1],
      tol = 5e-5,
      label = sprintf("RD/RRm1 row %d", as.integer(r[1]))
    )
  }
})

test_that("predictnl: mlogit ci() for risk difference", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "quietly mlogit insure age male nonwhite i.site, nolog",
      "predictnl RD = predict(outcome(Prepaid)) - predict(outcome(Indemnity)), ci(RD_lcl RD_rcl)",
      "list RD RD_lcl RD_rcl age male nonwhite in 1/10"
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
  expect_manual_output_match(res, "note: confidence intervals calculated using Z critical values\\.")

  # Manual p. 11.
  rows <- list(
    c(1,  -0.2303744, -0.4499073, -0.0108415, 73.722107, 0, 0),
    c(2,   0.0266902, -0.1340948,  0.1874752, 27.89595,  0, 0),
    c(3,  -0.0768078, -0.2338625,  0.080247,  37.541397, 0, 0),
    c(4,   0.1710702, -0.0468844,  0.3890248, 23.641327, 0, 1),
    c(5,  -0.0448509, -0.1825929,  0.092891,  40.470901, 0, 0),
    c(6,   0.0165251, -0.1391577,  0.1722078, 29.683777, 0, 0),
    c(7,  -0.0391535, -0.177482,   0.099175,  39.468857, 0, 0),
    c(8,   0.22382,    0.0179169,  0.4297231, 26.702255, 1, 0),
    c(9,  -0.0388409, -0.2595044,  0.1818226, 63.101974, 0, 1),
    c(10, -0.2437626, -0.4363919, -0.0511332, 69.839828, 0, 0)
  )
  for (r in rows) {
    expect_manual_row_approx(
      res,
      sprintf("^\\s*%d\\.\\s+", as.integer(r[1])),
      r[-1],
      tol = 5e-6,
      label = sprintf("RD CI row %d", as.integer(r[1]))
    )
  }
})
