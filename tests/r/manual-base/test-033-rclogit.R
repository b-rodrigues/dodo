# Stata 19 Base Reference Manual — clogit
# https://www.stata.com/manuals/rclogit.pdf
#
# Examples 1–4 use clogitid (369 obs, 66 groups), lowbirth2 (112 matched
# pairs), an inline weighted 1:1 matched table, and union (26,200 obs,
# 4,434 groups). Example 1 also tabulates group case counts k1 and T.

test_that("clogit: manual examples 1-4 estimates, odds ratios, and group counts", {
  res <- run_manual_example(
    c(
      'use "clogitid.dta", clear',
      "list y x1 x2 id in 1/11",
      "clogit y x1 x2, group(id)",
      "by id, sort: generate k1 = sum(y)",
      "by id: replace k1 = . if _n < _N",
      "by id: generate T = sum(y<.)",
      "by id: replace T = . if _n < _N",
      "tabulate k1",
      "tabulate T",
      'use "lowbirth2.dta", clear',
      "describe",
      "list low lwt smoke pairid in 1/10",
      "clogit low lwt smoke ptd ht ui i.race, group(pairid) nolog",
      "clogit, or",
      "test 2.race 3.race",
      "clogit low smoke, group(pairid) or",
      "keep low smoke pairid",
      "reshape wide smoke, i(pairid) j(low 0 1)",
      'use "union.dta", clear',
      "clogit union age grade not_smsa south black, group(idcode)",
      "by idcode, sort: generate fraction = sum(union)/sum(union < .)",
      "by idcode: replace fraction = . if _n < _N",
      "tabulate fraction",
      "clear",
      "input id case exposed weight",
      "1 1 1 8",
      "1 0 1 8",
      "2 1 1 22",
      "2 0 0 22",
      "3 1 0 8",
      "3 0 1 8",
      "4 1 0 18",
      "4 0 0 18",
      "end",
      "clogit case exposed [w=weight], group(id) or"
    ),
    data = c("clogitid", "lowbirth2", "union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: listed rows.
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(0, 0, 4, 1014), tol = 1e-6, label = "clogitid row 1")
  expect_manual_row_approx(res, "^\\s*4\\.\\s+", c(1, 1, 8, 1014), tol = 1e-6, label = "clogitid row 4")
  expect_manual_row_approx(res, "^\\s*7\\.\\s+", c(1, 1, 10, 1017), tol = 1e-6, label = "clogitid row 7")
  expect_manual_row_approx(res, "^\\s*11\\.\\s+", c(1, 1, 9, 1019), tol = 1e-6, label = "clogitid row 11")

  # Example 1.
  expect_manual_output_match(res, "Number of obs =\\s+369")
  expect_manual_output_match(res, "LR chi2\\(2\\) =\\s+9\\.07")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0107")
  expect_manual_output_match(res, "Log likelihood =\\s+-123\\.41386")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.0355")
  expect_manual_output_match(res, "x1\\s+\\.653363\\s+\\.2875215\\s+2\\.27\\s+0\\.023\\s+\\.0898312\\s+1\\.216895")
  expect_manual_output_match(res, "x2\\s+\\.0659169\\s+\\.0449555\\s+1\\.47\\s+0\\.143\\s+-?\\.?0221943\\s+\\.1540281")
  expect_manual_output_match(res, "multiple positive outcomes within groups encountered")
  expect_manual_output_match(res, "1\\s+48\\s+72\\.73\\s+72\\.73")
  # First row of group-size table T in clogitid.dta is T = 2 (5 groups, 7.58%).
  expect_manual_output_match(res, "2\\s+5\\s+7\\.58\\s+7\\.58")
  expect_manual_output_match(res, "10\\s+2\\s+3\\.03\\s+100\\.00")

  # Example 2: describe and list.
  expect_manual_output_match(res, "Observations:\\s+112")
  expect_manual_output_match(res, "Variables:\\s+9")
  expect_manual_output_match(res, "pairid\\s+byte\\s+%8\\.0g\\s+Case-control pair ID")
  expect_manual_output_match(res, "low\\s+byte\\s+%8\\.0g\\s+Baby has low birthweight")
  expect_manual_output_match(res, "lwt\\s+int\\s+%8\\.0g\\s+Mother's last menstrual weight")
  expect_manual_output_match(res, "race\\s+byte\\s+%9\\.0g\\s+race\\s+Race of mother")
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(0, 135, 0, 1), tol = 1e-6, label = "lowbirth2 row 1")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+", c(1, 101, 1, 1), tol = 1e-6, label = "lowbirth2 row 2")
  expect_manual_row_approx(res, "^\\s*10\\.\\s+", c(1, 110, 1, 5), tol = 1e-6, label = "lowbirth2 row 10")

  # Example 2.
  expect_manual_output_match(res, "Number of obs =\\s+112")
  expect_manual_output_match(res, "LR chi2\\(7\\) =\\s+26\\.04")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0005")
  expect_manual_output_match(res, "Log likelihood =\\s+-25\\.794271")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.3355")
  expect_manual_output_match(res, "lwt\\s+-?\\.?0183757\\s+\\.0100806\\s+-1\\.82\\s+0\\.068\\s+-?\\.?0381333\\s+\\.0013819")
  expect_manual_output_match(res, "smoke\\s+1\\.400656\\s+\\.6278396\\s+2\\.23\\s+0\\.026\\s+\\.1701131\\s+2\\.631199")
  expect_manual_output_match(res, "ptd\\s+1\\.808009\\s+\\.7886502\\s+2\\.29\\s+0\\.022\\s+\\.2622828\\s+3\\.353735")
  expect_manual_output_match(res, "ht\\s+2\\.361152\\s+1\\.086128\\s+2\\.17\\s+0\\.030\\s+\\.2323796\\s+4\\.489924")
  expect_manual_output_match(res, "ui\\s+1\\.401929\\s+\\.6961585\\s+2\\.01\\s+0\\.044\\s+\\.0374836\\s+2\\.766375")
  expect_manual_output_match(res, "Black\\s+\\.5713643\\s+\\.689645\\s+0\\.83\\s+0\\.407\\s+-?\\.?7803149\\s+1\\.923044")
  expect_manual_output_match(res, "Other\\s+-?\\.?0253148\\s+\\.6992044\\s+-0\\.04\\s+0\\.971\\s+-1\\.39573\\s+1\\.345101")
  expect_manual_output_match(res, "Odds ratio")
  expect_manual_output_match(res, "smoke\\s+4\\.057862\\s+2\\.547686\\s+2\\.23\\s+0\\.026\\s+1\\.185439\\s+13\\.89042")
  expect_manual_output_match(res, "chi2\\( 2\\) =\\s+0\\.88")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.6436")
  expect_manual_output_match(res, "smoke\\s+2\\.75\\s+1\\.135369\\s+2\\.45\\s+0\\.014\\s+1\\.224347\\s+6\\.176763")

  # Example 4: union fixed-effects logit.
  expect_manual_output_match(res, "2,744 groups \\(14,165 obs\\) omitted")
  expect_manual_output_match(res, "black omitted because of no within-group variance")
  expect_manual_output_match(res, "Number of obs =\\s+12,035")
  expect_manual_output_match(res, "LR chi2\\(4\\) =\\s+68\\.09")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0000")
  expect_manual_output_match(res, "Log likelihood =\\s+-4516\\.1385")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.0075")
  expect_manual_output_match(res, "age\\s+\\.0170301\\s+\\.004146\\s+4\\.11\\s+0\\.000\\s+\\.0089042\\s+\\.0251561")
  expect_manual_output_match(res, "grade\\s+\\.0853572\\s+\\.0418781\\s+2\\.04\\s+0\\.042\\s+\\.0032777\\s+\\.1674368")
  expect_manual_output_match(res, "not_smsa\\s+\\.0083678\\s+\\.1127963\\s+0\\.07\\s+0\\.941\\s+-?\\.?2127088\\s+\\.2294445")
  expect_manual_output_match(res, "south\\s+-?\\.?748023\\s+\\.1251752\\s+-5\\.98\\s+0\\.000\\s+-?\\.?9933619\\s+-?\\.?5026842")
  expect_manual_output_match(res, "black\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(res, "^\\s*0\\s+", c(2481, 55.95, 55.95), tol = 1e-2, label = "fraction==0")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(263, 5.93, 100.00), tol = 1e-2, label = "fraction==1")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(4434, 100.00), tol = 1e-2, label = "fraction Total")

  # Example 3: weighted 1:1 matched data.
  expect_manual_output_match(res, "frequency weights assumed")
  expect_manual_output_match(res, "Number of obs =\\s+112")
  expect_manual_output_match(res, "Log likelihood =\\s+-35\\.419282")
  expect_manual_output_match(res, "exposed\\s+2\\.75\\s+1\\.135369\\s+2\\.45\\s+0\\.014\\s+1\\.224347\\s+6\\.176763")
})

test_that("clogit: R oracle reproduces conditional logistic fits and omitted groups", {
  fit_clogit_direct <- function(X, y, id, group_weight = NULL) {
    groups <- split(seq_along(y), id)
    y_split <- split(y, id)
    if (!is.null(group_weight)) {
      w_split <- split(group_weight, id)
    }
    ll <- function(b) {
      eta <- as.numeric(X %*% b)
      total <- 0
      for (nm in names(groups)) {
        idx <- groups[[nm]]
        yy <- y_split[[nm]]
        k <- sum(yy)
        if (k == 0 || k == length(yy)) next
        w <- exp(eta[idx] - max(eta[idx]))
        poly <- numeric(k + 1)
        poly[1] <- 1
        for (wi in w) {
          for (d in rev(seq_len(k))) {
            poly[d + 1] <- poly[d + 1] + wi * poly[d]
          }
        }
        loglik <- sum(eta[idx][yy == 1]) - k * max(eta[idx]) - log(poly[k + 1])
        wt <- if (is.null(group_weight)) 1 else w_split[[nm]][1]
        total <- total + wt * loglik
      }
      -total
    }
    obj <- function(b) {
      eta <- as.numeric(X %*% b)
      p <- exp(eta) / (1 + exp(eta))
      sp <- split(seq_along(y), id)
      sy <- split(y, id)
      grad <- numeric(ncol(X))
      for (nm in names(sp)) {
        idx <- sp[[nm]]
        yy <- sy[[nm]]
        k <- sum(yy)
        if (k == 0 || k == length(yy)) next
        # gradient via finite differences on group contribution is simple and robust
        w <- exp(eta[idx] - max(eta[idx]))
        poly <- numeric(k + 1)
        poly[1] <- 1
        for (wi in w) for (d in rev(seq_len(k))) poly[d + 1] <- poly[d + 1] + wi * poly[d]
        # derivative of log poly[k+1] wrt eta_i = w_i * poly_without_i[k] / poly[k+1]
        for (pos in seq_along(idx)) {
          w2 <- w[-pos]
          p2 <- numeric(k + 1)
          p2[1] <- 1
          for (wi in w2) for (d in rev(seq_len(k))) p2[d + 1] <- p2[d + 1] + wi * p2[d]
          dlogden <- if (k >= 1) w[pos] * p2[k] / poly[k + 1] else 0
          dloglik <- (if (yy[pos] == 1) 1 else 0) - dlogden
          wt <- if (is.null(group_weight)) 1 else w_split[[nm]][1]
          grad <- grad - wt * dloglik * X[idx[pos], ]
        }
      }
      grad
    }
    # group weights are constant within group for example 3
    w_split <- if (is.null(group_weight)) NULL else split(group_weight, id)
    opt <- optim(rep(0, ncol(X)), ll, gr = obj, method = "BFGS",
                 control = list(reltol = 1e-12, maxit = 1000))
    list(coef = opt$par, ll = -opt$value, convergence = opt$convergence)
  }

  d <- haven::read_dta(manual_data_path("clogitid"))
  X1 <- cbind(d$x1, d$x2)
  f1 <- fit_clogit_direct(X1, d$y, d$id)
  expect_equal(f1$convergence, 0)
  expect_equal(unname(f1$coef), c(0.653363, 0.0659169), tolerance = 5e-5)
  expect_equal(f1$ll, -123.41386, tolerance = 5e-5)

  d2 <- haven::read_dta(manual_data_path("lowbirth2"))
  X2 <- cbind(1, d2$lwt, d2$smoke, d2$ptd, d2$ht, d2$ui,
              as.numeric(d2$race == 2), as.numeric(d2$race == 3))
  f2 <- fit_clogit_direct(X2, d2$low, d2$pairid)
  expect_equal(f2$convergence, 0)
  expect_equal(unname(f2$coef[-1]),
               c(-0.0183757, 1.400656, 1.808009, 2.361152, 1.401929,
                 0.5713643, -0.0253148), tolerance = 1e-3)
  expect_equal(f2$ll, -25.794271, tolerance = 1e-4)

  X2s <- cbind(d2$smoke)
  f2s <- fit_clogit_direct(X2s, d2$low, d2$pairid)
  expect_equal(unname(f2s$coef), 1.0116009, tolerance = 1e-4)
  expect_equal(exp(unname(f2s$coef)), 2.75, tolerance = 1e-4)
  expect_equal(f2s$ll, -35.419282, tolerance = 1e-5)

  # Example 3: weighted 1:1 matched table.
  id3 <- c(1, 1, 2, 2, 3, 3, 4, 4)
  case3 <- c(1, 0, 1, 0, 1, 0, 1, 0)
  exposed3 <- c(1, 1, 1, 0, 0, 1, 0, 0)
  weight3 <- c(8, 8, 22, 22, 8, 8, 18, 18)
  f3 <- fit_clogit_direct(cbind(exposed3), case3, id3, weight3)
  expect_equal(f3$convergence, 0)
  expect_equal(exp(unname(f3$coef)), 2.75, tolerance = 1e-4)
  expect_equal(f3$ll, -35.419282, tolerance = 1e-5)

  # Example 4: deterministic omitted-group and sample-size facts.
  u <- haven::read_dta(manual_data_path("union"))
  sp <- split(u$union, u$idcode)
  all0 <- sum(vapply(sp, function(z) all(z == 0), logical(1)))
  all1 <- sum(vapply(sp, function(z) all(z == 1), logical(1)))
  keep <- vapply(sp, function(z) any(z == 0) && any(z == 1), logical(1))
  expect_equal(all0, 2481)
  expect_equal(all1, 263)
  expect_equal(all0 + all1, 2744)
  expect_equal(sum(lengths(sp)[keep]), 12035)
  expect_equal(max(tapply(u$black, u$idcode, function(z) max(z) - min(z))), 0)
})

test_that("clogit: stored e() results match Stata 19 manual", {
  res <- run_manual_example(
    c(
      'use "clogitid.dta", clear',
      "clogit y x1 x2, group(id)",
      'display "E1_N=" e(N)',
      'display "E1_K=" e(k)',
      'display "E1_DFM=" e(df_m)',
      'display "E1_LL=" e(ll)',
      'display "E1_LL0=" e(ll_0)',
      'display "E1_CHI2=" e(chi2)',
      'display "E1_P=" e(p)',
      'display "E1_R2P=" e(r2_p)',
      'display "E1_CONV=" e(converged)',
      'display "E1_CMD=" e(cmd)',
      'display "E1_DEP=" e(depvar)',
      'display "E1_GRP=" e(group)',
      'display "E1_MULT=" e(multiple)',
      'display "E1_CT=" e(chi2type)',
      'use "union.dta", clear',
      "clogit union age grade not_smsa south black, group(idcode)",
      'display "E4_N=" e(N)',
      'display "E4_NDROP=" e(N_drop)',
      'display "E4_NGDROP=" e(N_group_drop)',
      'display "E4_K=" e(k)',
      'display "E4_DFM=" e(df_m)',
      'display "E4_LL=" e(ll)',
      'display "E4_CHI2=" e(chi2)',
      'display "E4_R2P=" e(r2_p)'
    ),
    data = c("clogitid", "union")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "E1_N"), 369)
  expect_equal(manual_num(res, "E1_K"), 2)
  expect_equal(manual_num(res, "E1_DFM"), 2)
  expect_equal(manual_num(res, "E1_LL"), -123.41386, tolerance = 1e-5)
  expect_equal(manual_num(res, "E1_CHI2"), 9.07, tolerance = 5e-3)
  expect_equal(manual_num(res, "E1_P"), 0.0107, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1_R2P"), 0.0355, tolerance = 1e-4)
  expect_equal(manual_num(res, "E1_CONV"), 1)
  expect_identical(manual_tag(res, "E1_CMD"), "clogit")
  expect_identical(manual_tag(res, "E1_DEP"), "y")
  expect_identical(manual_tag(res, "E1_GRP"), "id")
  expect_identical(manual_tag(res, "E1_MULT"), "multiple")
  expect_identical(manual_tag(res, "E1_CT"), "LR")

  expect_equal(manual_num(res, "E4_N"), 12035)
  expect_equal(manual_num(res, "E4_NDROP"), 14165)
  expect_equal(manual_num(res, "E4_NGDROP"), 2744)
  expect_equal(manual_num(res, "E4_K"), 5)
  expect_equal(manual_num(res, "E4_DFM"), 4)
  expect_equal(manual_num(res, "E4_LL"), -4516.1385, tolerance = 1e-4)
  expect_equal(manual_num(res, "E4_CHI2"), 68.09, tolerance = 1e-2)
  expect_equal(manual_num(res, "E4_R2P"), 0.0075, tolerance = 1e-4)
})

test_that("clogit: Example 2 technical note mcc comparison", {
  res <- run_manual_example(
    c(
      'use "lowbirth2.dta", clear',
      "keep low smoke pairid",
      "reshape wide smoke, i(pairid) j(low 0 1)",
      "mcc smoke1 smoke0"
    ),
    data = c("lowbirth2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "McNemar's chi2\\(1\\)\\s*=\\s*6\\.53\\s+Prob > chi2\\s*=\\s*0\\.0106")
  expect_manual_output_match(res, "Exact McNemar significance probability\\s*=\\s*0\\.0161")
  expect_manual_row_approx(res, "^\\s*difference\\s+", c(0.25, 0.0519726, 0.4480274), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*ratio\\s+", c(1.875, 1.148685, 3.060565), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*rel\\. diff\\.\\s+", c(0.35, 0.1336258, 0.5663742), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*odds ratio\\s+", c(2.75, 1.179154, 7.143667), tol = 1e-5)
})
