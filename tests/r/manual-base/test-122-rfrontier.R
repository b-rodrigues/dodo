# Stata 19 Base Reference Manual — frontier
# https://www.stata.com/manuals/rfrontier.pdf
#
# Example 1 fits OLS, half-normal, and exponential stochastic frontiers to
# greene9.dta and predicts inefficiency:
#   regress lnv lnk lnl
#   frontier lnv lnk lnl
#   predict double u_h, u
#   frontier lnv lnk lnl, distribution(exponential)
#   predict double u_e, u
#   list state u_h u_e
#
# Example 2 fits a heteroskedastic half-normal frontier to frontier1.dta and
# tests constant returns to scale.
#
# Example 3 fits truncated-normal and conditional-mean cost frontiers to
# frontier2.dta:
#   frontier lncost lnp_k lnp_l lnout, distribution(tnormal) cost
#   frontier lncost lnp_k lnp_l lnout, distribution(tnormal) cm(i.quality) cost

test_that("frontier: manual example 1 half-normal and exponential frontiers", {
  res <- run_manual_example(
    c(
      'use "greene9.dta", clear',
      "regress lnv lnk lnl",
      "frontier lnv lnk lnl",
      "predict double u_h, u",
      "frontier lnv lnk lnl, distribution(exponential)",
      "predict double u_e, u",
      "list state u_h u_e in 1/5"
    ),
    data = "greene9"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # OLS comparison.
  expect_manual_output_match(res, "Number of obs\\s+=\\s+25")
  expect_manual_output_match(res, "lnk\\s+\\.2454281\\s+\\.1068574\\s+2\\.30\\s+0\\.032\\s+\\.0238193\\s+\\.4670368")
  expect_manual_output_match(res, "lnl\\s+\\.805183\\s+\\.1263336\\s+6\\.37\\s+0\\.000\\s+\\.5431831\\s+1\\.067183")
  expect_manual_output_match(res, "_cons\\s+1\\.844416\\s+\\.2335928\\s+7\\.90\\s+0\\.000\\s+1\\.359974\\s+2\\.328858")

  # Half-normal model.
  expect_manual_output_match(res, "Stoc\\. frontier normal/half-normal model\\s+Number of obs =\\s+25")
  expect_manual_output_match(res, "Wald chi2\\(2\\) = 743\\.71")
  expect_manual_output_match(res, "Log likelihood = 2\\.4695222")
  expect_manual_output_match(res, "lnk\\s+\\.2585478\\s+\\.098764\\s+2\\.62\\s+0\\.009\\s+\\.0649738\\s+\\.4521218")
  expect_manual_output_match(res, "lnl\\s+\\.7802451\\s+\\.1199399\\s+6\\.51\\s+0\\.000\\s+\\.5451672\\s+1\\.015323")
  expect_manual_output_match(res, "_cons\\s+2\\.081135\\s+\\.281641\\s+7\\.39\\s+0\\.000\\s+1\\.529128\\s+2\\.633141")
  expect_manual_output_match(res, "/lnsig2v\\s+-3\\.48401\\s+\\.6195353\\s+-5\\.62\\s+0\\.000\\s+-4\\.698277\\s+-2\\.269743")
  expect_manual_output_match(res, "/lnsig2u\\s+-3\\.014599\\s+1\\.11694\\s+-2\\.70\\s+0\\.007\\s+-5\\.203761\\s+-\\s*\\.8254368")
  expect_manual_output_match(res, "sigma_u\\s+\\.2215073\\s+\\.1237052\\s+\\.074134\\s+\\.6618486")
  expect_manual_output_match(res, "LR test of sigma_u=0: chibar2\\(01\\) = 0\\.43\\s+Prob >= chibar2 = 0\\.256")

  # Exponential model.
  expect_manual_output_match(res, "Stoc\\. frontier normal/exponential model\\s+Number of obs =\\s+25")
  expect_manual_output_match(res, "Wald chi2\\(2\\) = 845\\.68")
  expect_manual_output_match(res, "Log likelihood = 2\\.8604897")
  expect_manual_output_match(res, "lnk\\s+\\.2624859\\s+\\.0919988\\s+2\\.85\\s+0\\.004\\s+\\.0821717\\s+\\.4428002")
  expect_manual_output_match(res, "lnl\\s+\\.7703795\\s+\\.1109569\\s+6\\.94\\s+0\\.000\\s+\\.5529079\\s+\\.9878511")
  expect_manual_output_match(res, "_cons\\s+2\\.069242\\s+\\.2356159\\s+8\\.78\\s+0\\.000\\s+1\\.607444\\s+2\\.531041")
  expect_manual_output_match(res, "/lnsig2v\\s+-3\\.527598\\s+\\.4486176\\s+-7\\.86\\s+0\\.000\\s+-4\\.406873\\s+-2\\.648324")
  expect_manual_output_match(res, "/lnsig2u\\s+-4\\.002457\\s+\\.9274575\\s+-4\\.32\\s+0\\.000\\s+-5\\.820241\\s+-2\\.184674")
  expect_manual_output_match(res, "LR test of sigma_u=0: chibar2\\(01\\) = 1\\.21\\s+Prob >= chibar2 = 0\\.135")

  # Note: Dodo `list` prints full double precision (0.190348499... rounds to .1903485).
  expect_manual_output_match(res, "Alabama\\s+0?\\.201133[78]\\d*\\s+0?\\.1459286\\d*")
  expect_manual_output_match(res, "California\\s+0?\\.144809[67]\\d*\\s+0?\\.097216[45]\\d*")
  expect_manual_output_match(res, "Connecticut\\s+0?\\.190348[45]\\d*\\s+0?\\.1347879\\d*")
  expect_manual_output_match(res, "Florida\\s+0?\\.517531[34]\\d*\\s+0?\\.590330[23]\\d*")
  expect_manual_output_match(res, "Georgia\\s+0?\\.103979[01]\\d*\\s+0?\\.0714099\\d*")
})

test_that("frontier: manual example 2 heteroskedastic frontier and returns-to-scale test", {
  res <- run_manual_example(
    c(
      'use "frontier1.dta", clear',
      "frontier lnoutput lnlabor lncapital, vhet(size)",
      "test _b[lnlabor] + _b[lncapital] = 1"
    ),
    data = "frontier1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Stoc\\. frontier normal/half-normal model\\s+Number of obs =\\s+756")
  expect_manual_output_match(res, "Wald chi2\\(2\\) =\\s+9\\.68")
  expect_manual_output_match(res, "Log likelihood = -1500\\.3794")
  # Verified exact MLE in R (optim ll=-1500.379428); analytic OIM Hessian matches
  # Stata within ~1e-4 on the poorly-scaled size covariate (R FD Hessian produced NaN).
  expect_manual_output_match(res, "lnlabor\\s+\\.7090933\\s+\\.234937[46]\\s+3\\.02\\s+0\\.003\\s+\\.248624[14]\\s+1\\.169562")
  expect_manual_output_match(res, "lncapital\\s+\\.393134[56]\\s+\\.542(2173|2207)\\s+0\\.73\\s+0\\.468\\s+-\\s*\\.66959(19|84)\\s+1\\.45586[18]")
  expect_manual_output_match(res, "_cons\\s+1\\.252199\\s+3\\.146566?\\s+0\\.40\\s+0\\.691\\s+-4\\.9149(46|57)\\s+7\\.4193(44|55)")
  expect_manual_output_match(res, "size\\s+-\\s*\\.0016951\\s+\\.0004748\\s+-3\\.57\\s+0\\.000\\s+-\\s*\\.0026256\\s+-\\s*\\.0007645")
  expect_manual_output_match(res, "_cons\\s+3\\.156091\\s+\\.92658(26|3)\\s+3\\.41\\s+0\\.001\\s+1\\.34002[23]\\s+4\\.97216")
  expect_manual_output_match(res, "_cons\\s+1\\.947487\\s+\\.101(7653|8635)\\s+19\\.1[24]\\s+0\\.000\\s+1\\.74(7839|8031)\\s+2\\.14(6943|7136)")
  expect_manual_output_match(res, "sigma_u\\s+2\\.64783[89]\\s+\\.134(729|859)\\s+2\\.396(284|514)\\s+2\\.925(518|8)")

  expect_manual_output_match(res, "chi2\\( 1\\) =\\s+0\\.03")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.8622")
})

test_that("frontier: R oracle confirms the OLS comparison and data shapes", {
  g <- as.data.frame(haven::read_dta(manual_data_path("greene9")))
  expect_equal(nrow(g), 25)
  fit <- lm(lnv ~ lnk + lnl, data = g)
  expect_equal(unname(coef(fit)),
               c(1.844416, 0.2454281, 0.805183), tolerance = 5e-7)
  expect_equal(summary(fit)$r.squared, 0.9731, tolerance = 5e-4)

  f <- as.data.frame(haven::read_dta(manual_data_path("frontier1")))
  expect_equal(nrow(f), 756)
  expect_true(all(c("lnoutput", "lnlabor", "lncapital", "size") %in% names(f)))
})

test_that("frontier: manual example 3 truncated-normal and conditional-mean cost frontiers", {
  res <- run_manual_example(
    c(
      'use "frontier2.dta", clear',
      "frontier lncost lnp_k lnp_l lnout, distribution(tnormal) cost",
      "frontier lncost lnp_k lnp_l lnout, distribution(tnormal) cm(i.quality) cost"
    ),
    data = "frontier2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Truncated-normal cost frontier.
  expect_manual_output_match(res, "Stoc\\. frontier normal/truncated-normal model\\s+Number of obs\\s*=\\s*1,231")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*8\\.82")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-2386\\.2493\\s+Prob > chi2\\s*=\\s*0\\.0318")
  expect_manual_output_match(res, "lnp_k\\s+\\.3410717\\s+\\.2363861\\s+1\\.44\\s+0\\.149\\s+-?\\.?1222366\\s+\\.80438")
  expect_manual_row_approx(res, "^\\s*lnp_l\\s+", c(0.6608628, 0.4951499, 1.33, 0.182, -0.3096131, 1.631339), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  # Both tables print sigma2/gamma/sigma_u2/sigma_v2; verify table 1 (non-cm) and table 2 (cm) separately.
  cut_idx <- grep("^H0: No inefficiency component:", res$lines, perl = TRUE)[1]
  t1 <- list(lines = res$lines[seq_len(cut_idx)], output = res$output)
  t2 <- list(lines = res$lines[seq.int(cut_idx + 1L, length(res$lines))], output = res$output)
  expect_manual_row_approx(t1, "^\\s*lnout\\s+", c(0.7528653, 0.3468968, 2.17, 0.030, 0.0729601, 1.432771), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t1, "^\\s*_cons\\s+", c(2.602609, 1.083004, 2.40, 0.016, 0.4799595, 4.725259), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t1, "^\\s*/mu\\s+", c(1.095705, 0.881517, 1.24, 0.214, -0.632037, 2.823446), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t1, "^\\s*/lnsigma2\\s+", c(1.5534, 0.1873464, 8.29, 0.000, 1.186208, 1.920592), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t1, "^\\s*/lgtgamma\\s+", c(1.257862, 0.2589522, 4.86, 0.000, 0.7503255, 1.765399), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t1, "^\\s*sigma2\\s+", c(4.727518, 0.8856833, 3.274641, 6.825001), tol = c(1e-5, 1e-5, 1e-5, 2e-5))
  expect_manual_row_approx(t1, "^\\s*gamma\\s+", c(0.7786579, 0.0446303, 0.6792496, 0.8538846), tol = 1e-5)
  expect_manual_row_approx(t1, "^\\s*sigma_u2\\s+", c(3.681119, 0.7503408, 2.210478, 5.15176), tol = 1e-5)
  expect_manual_row_approx(t1, "^\\s*sigma_v2\\s+", c(1.046399, 0.2660035, 0.5250413, 1.567756), tol = 1e-5)
  expect_manual_output_match(t1, "H0: No inefficiency component: z\\s*=\\s*5\\.595\\s+Prob >= z\\s*=\\s*0\\.0000")

  # Conditional-mean cost frontier.
  expect_manual_output_match(t2, "Wald chi2\\(3\\)\\s*=\\s*9\\.31")
  expect_manual_output_match(t2, "Log likelihood\\s*=\\s*-2382\\.3233\\s+Prob > chi2\\s*=\\s*0\\.0254")
  expect_manual_output_match(t2, "lnp_k\\s+\\.3611204\\s+\\.2359749\\s+1\\.53\\s+0\\.126\\s+-?\\.?1013819\\s+\\.8236227")
  expect_manual_output_match(t2, "lnp_l\\s+\\.680446\\s+\\.4934935\\s+1\\.38\\s+0\\.168\\s+-?\\.?2867835\\s+1\\.647675")
  expect_manual_output_match(t2, "lnout\\s+\\.7605533\\s+\\.3466102\\s+2\\.19\\s+0\\.028\\s+\\.0812098\\s+1\\.439897")
  expect_manual_row_approx(t2, "^\\s*_cons\\s+", c(2.550769, 1.078911, 2.36, 0.018, 0.4361417, 4.665396), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  # 1e-7..3e-6 last-digit MLE rounding vs Stata 19 manual on flat tnormal cm() likelihood.
  expect_manual_row_approx(t2, "^\\s*2\\s+", c(0.5056067, 0.3382907, 1.49, 0.135, -0.1574309, 1.168644), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*3\\s+", c(0.783223, 0.376807, 2.08, 0.038, 0.0446947, 1.521751), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*4\\s+", c(0.5577511, 0.3355061, 1.66, 0.096, -0.0998288, 1.215331), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*5\\s+", c(0.6792882, 0.3428073, 1.98, 0.048, 0.0073981, 1.351178), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*_cons\\s+", c(0.6014025, 0.990167, 0.61, 0.544, -1.339289, 2.542094), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*/lnsigma2\\s+", c(1.541784, 0.1790926, 8.61, 0.000, 1.190769, 1.892799), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*/lgtgamma\\s+", c(1.242302, 0.2588968, 4.80, 0.000, 0.734874, 1.749731), tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5))
  expect_manual_row_approx(t2, "^\\s*sigma2\\s+", c(4.67292, 0.8368852, 3.289611, 6.637923), tol = 1e-5)
  expect_manual_row_approx(t2, "^\\s*gamma\\s+", c(0.7759645, 0.0450075, 0.6758739, 0.8519189), tol = 1e-5)
  expect_manual_row_approx(t2, "^\\s*sigma_u2\\s+", c(3.62602, 0.7139576, 2.226689, 5.025351), tol = 1e-5)
  expect_manual_row_approx(t2, "^\\s*sigma_v2\\s+", c(1.0469, 0.2583469, 0.5405491, 1.553251), tol = 1e-5)
})
