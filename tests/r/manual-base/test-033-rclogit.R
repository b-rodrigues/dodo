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
      "clogit low lwt smoke ptd ht ui i.race, group(pairid) nolog",
      "clogit, or",
      "test 2.race 3.race",
      "clogit low smoke, group(pairid) or",
      'use "union.dta", clear',
      "clogit union age grade not_smsa south black, group(idcode)",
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
