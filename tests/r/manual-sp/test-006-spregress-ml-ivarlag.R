# Manual entry: [SP] spregress — ML, ivarlag(), replay, and edge cases
# URL: https://www.stata.com/manuals/spspregress.pdf

test_that("spregress ml dvarlag + errorlag matches Stata 19 homicide1990 example", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spregress hrate ln_population ln_pdensity gini, ml dvarlag(W) errorlag(W)
display "B_LNPOP=" %18.12f _b[ln_population]
display "B_LNDEN=" %18.12f _b[ln_pdensity]
display "B_GINI=" %18.12f _b[gini]
display "B_CONS=" %18.12f _b[_cons]
display "B_WY=" %18.12f _b[W:hrate]
display "B_WE=" %18.12f _b[W:e.hrate]
display "B_VAR=" %18.12f _b[var(e.hrate)]
display "SE_LNPOP=" %18.12f _se[ln_population]
display "SE_LNDEN=" %18.12f _se[ln_pdensity]
display "SE_GINI=" %18.12f _se[gini]
display "SE_CONS=" %18.12f _se[_cons]
display "SE_WY=" %18.12f _se[W:hrate]
display "SE_WE=" %18.12f _se[W:e.hrate]
display "SE_VAR=" %18.12f _se[var(e.hrate)]
display "LL=" %18.10f e(ll)
display "R2P=" %10.4f e(r2_p)
display "CHI2=" %10.2f e(chi2)
display "CHI2_C=" %10.2f e(chi2_c)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Maximum likelihood estimates")
  expect_manual_num_approx(res, "LL", -4556.7539, tol = 1e-2)
  expect_manual_num_approx(res, "B_LNPOP", 0.5268248, tol = 1e-4)
  expect_manual_num_approx(res, "B_LNDEN", 0.5269135, tol = 1e-4)
  expect_manual_num_approx(res, "B_GINI", 91.44471, rel_tol = 1e-4)
  expect_manual_num_approx(res, "B_CONS", -32.8348, rel_tol = 1e-4)
  expect_manual_num_approx(res, "B_WY", -0.1850846, tol = 5e-4)
  expect_manual_num_approx(res, "B_WE", 0.6244211, tol = 5e-4)
  expect_manual_num_approx(res, "B_VAR", 34.79054, rel_tol = 5e-4)
  expect_manual_num_approx(res, "SE_LNPOP", 0.3038838, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_LNDEN", 0.3136227, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_GINI", 6.263932, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_CONS", 3.205075, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_WY", 0.1218453, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_WE", 0.0897639, rel_tol = 5e-3)
  expect_manual_num_approx(res, "SE_VAR", 1.599235, rel_tol = 5e-3)
  expect_manual_num_approx(res, "R2P", 0.1590, tol = 5e-4)
  expect_manual_num_approx(res, "CHI2", 240.21, rel_tol = 5e-3)
  expect_manual_num_approx(res, "CHI2_C", 227.84, rel_tol = 5e-3)
})

test_that("spregress ml rejects vce(robust) and heteroskedastic with r(198)", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
capture spregress hrate ln_population gini, ml dvarlag(W) vce(robust)
display "RC_ROB=" _rc
capture spregress hrate ln_population gini, ml dvarlag(W) heteroskedastic
display "RC_HET=" _rc
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_ROB"), "198")
  expect_equal(manual_tag(res, "RC_HET"), "198")
})

test_that("spregress ml works with normalize(none) where spectral radius > 1", {
  set.seed(42)
  n <- 30
  W <- matrix(0, n, n)
  for (i in 1:n) {
    W[i, (i %% n) + 1] <- 1
    W[(i %% n) + 1, i] <- 1
  }
  # rho(W) = 2.0 > 1; true lambda = 0.25 (well inside (-0.5, 0.5))
  lam_true <- 0.25
  x <- rnorm(n)
  eps <- rnorm(n, sd = 0.5)
  y <- as.numeric(solve(diag(n) - lam_true * W, 2 + 1.5 * x + eps))

  # Compute exact R ML reference
  prof_ll <- function(lam) {
    yt <- as.numeric((diag(n) - lam * W) %*% y)
    fit <- lm(yt ~ x)
    s2 <- sum(resid(fit)^2) / n
    ld <- as.numeric(determinant(diag(n) - lam * W, logarithm = TRUE)$modulus)
    -0.5 * n * (log(2 * pi) + 1 + log(s2)) + ld
  }
  opt <- optimize(prof_ll, interval = c(-0.49, 0.49), maximum = TRUE)
  lam_ref <- opt$maximum
  fit_ref <- lm(as.numeric((diag(n) - lam_ref * W) %*% y) ~ x)

  df <- data.frame(id = seq_len(n), y = y, x = x)
  wd <- tempfile("sp-ml-none-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(wd, "d.dta"))
  # Write spmatrix export format
  lines <- c(as.character(n))
  for (i in 1:n) {
    lines <- c(lines, paste(c(i, sprintf("%.15f", W[i, ])), collapse = " "))
  }
  writeLines(lines, file.path(wd, "wnone.txt"))

  code <- '
use d.dta, clear
spset id
spmatrix import W using wnone.txt
spregress y x, ml dvarlag(W)
display "BLAM=" %18.12f _b[W:y]
display "BX=" %18.12f _b[x]
display "BCONS=" %18.12f _b[_cons]
display "LL=" %18.12f e(ll)
'
  dofile <- file.path(wd, "input.do")
  writeLines(code, dofile)
  res <- rhea::run_dodo(script = dofile, workdir = wd, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "BLAM", lam_ref, tol = 1e-4)
  expect_manual_num_approx(res, "BX", unname(coef(fit_ref)[2]), tol = 1e-4)
  expect_manual_num_approx(res, "BCONS", unname(coef(fit_ref)[1]), tol = 1e-4)
  expect_manual_num_approx(res, "LL", opt$objective, tol = 1e-3)
})

test_that("spregress ivarlag works for SLX and distinct-matrix Spatial Durbin", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spmatrix create idistance M
spgenerate w_gini = W*gini
spgenerate w_lnpop = W*ln_population
quietly regress hrate ln_population gini w_gini w_lnpop
local ols_b = _b[gini]
local ols_wg = _b[w_gini]
spregress hrate ln_population gini, gs2sls ivarlag(W: gini ln_population)
display "SLX_GINI=" %18.12f _b[gini]
display "SLX_WGINI=" %18.12f _b[W:gini]
display "OLS_GINI=" %18.12f `ols_b\'
display "OLS_WGINI=" %18.12f `ols_wg\'
spregress hrate ln_population gini, gs2sls dvarlag(M) ivarlag(W: gini)
display "SDM_WY=" %18.12f _b[M:hrate]
display "SDM_WGINI=" %18.12f _b[W:gini]
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  ols_b <- manual_num(res, "OLS_GINI")
  ols_wg <- manual_num(res, "OLS_WGINI")
  expect_manual_num_approx(res, "SLX_GINI", ols_b, tol = 1e-8)
  expect_manual_num_approx(res, "SLX_WGINI", ols_wg, tol = 1e-8)
  expect_true(is.finite(manual_num(res, "SDM_WY")))
  expect_true(is.finite(manual_num(res, "SDM_WGINI")))
})

test_that("spregress replay, level(), estimates store/restore, force, het, and parser checks", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
capture spregress hrate ln_population gini, gs2sls dvarlags(W)
display "RC_TYPO=" _rc
capture spregress hrate ln_population gini, gs2sls dvarlag(W) level(5)
display "RC_LVL=" _rc
spregress hrate ln_population gini, gs2sls dvarlag(W) errorlag(W) heteroskedastic
display "HET_WE=" %18.12f _b[W:e.hrate]
spregress hrate ln_population gini, gs2sls dvarlag(W)
estimates store sp1
regress hrate ln_population gini
estimates restore sp1
spregress, level(90)
display "REST_WY=" %18.12f _b[W:hrate]
spregress hrate ln_population gini in 1/500, gs2sls dvarlag(W) errorlag(W) force
display "FORCE_N=" e(N)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "RC_TYPO"), "198")
  expect_equal(manual_tag(res, "RC_LVL"), "198")
  expect_true(is.finite(manual_num(res, "HET_WE")))
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_true(is.finite(manual_num(res, "REST_WY")))
  expect_equal(manual_tag(res, "FORCE_N"), "500")
})

test_that("spivregress permits trailing exog and handles single-level factor vars", {
  code <- '
use dui_southern.dta, clear
spset
spmatrix create contiguity W
spivregress dui nondui (police = elect) vehicles i.dry, dvarlag(W)
display "B_VEH=" %18.12f _b[vehicles]
gen byte one = 1
spregress dui nondui i.one, gs2sls dvarlag(W)
display "B_NONDUI=" %18.12f _b[nondui]
display "ONE_CHI2=" %18.6f e(chi2)
display "ONE_P=" %18.6f e(p)
display "ONE_DFM=" e(df_m)
display "ONE_RANK=" e(rank)
gen double nd2 = 2 * nondui
spregress dui nondui nd2, gs2sls dvarlag(W)
display "COL_CHI2=" %18.6f e(chi2)
display "COL_DFM=" e(df_m)
display "COL_RANK=" e(rank)
display "COL_SE_ND2=" %18.12f _se[nd2]
matrix Tcol = r(table)
display "COL_RT_SE=" Tcol[2, 2]
'
  res <- run_manual_example(code, data = c("dui_southern.dta", "dui_southern_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "B_VEH")))
  expect_true(is.finite(manual_num(res, "B_NONDUI")))
  expect_true(is.finite(manual_num(res, "ONE_CHI2")))
  expect_true(is.finite(manual_num(res, "ONE_P")))
  expect_equal(manual_tag(res, "ONE_DFM"), "2")
  expect_equal(manual_tag(res, "ONE_RANK"), "3")
  expect_true(is.finite(manual_num(res, "COL_CHI2")))
  expect_equal(manual_tag(res, "COL_DFM"), "2")
  expect_equal(manual_tag(res, "COL_RANK"), "3")
  expect_equal(manual_num(res, "COL_SE_ND2"), 0)
  expect_equal(manual_tag(res, "COL_RT_SE"), ".")
  expect_manual_output_match(res, "\\(omitted\\)")
  expect_false(grepl("\\bNaN\\b", res$output))
})

test_that("spregress ml row-normalized homicide1990 uses BFS symmetrization cleanly", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity Wr, normalize(row)
spregress hrate ln_population gini, ml dvarlag(Wr) errorlag(Wr)
display "ROW_LL=" %18.6f e(ll)
display "ROW_WY=" %18.8f _b[Wr:hrate]
display "ROW_WE=" %18.8f _b[Wr:e.hrate]
display "ROW_VAR=" %18.8f _b[var(e.hrate)]
display "ROW_IDVAR=" e(idvar)
display "ROW_INDEPS=" e(indeps)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "ROW_LL")))
  expect_true(is.finite(manual_num(res, "ROW_WY")))
  expect_true(is.finite(manual_num(res, "ROW_WE")))
  expect_true(is.finite(manual_num(res, "ROW_VAR")))
  expect_equal(manual_tag(res, "ROW_IDVAR"), "_ID")
  expect_equal(manual_tag(res, "ROW_INDEPS"), "ln_population gini")
})

test_that("spregress/spivregress replay guards, paren guards, ivarlag endog rejection, and panel guard", {
  code <- '
use dui_southern.dta, clear
spset
spmatrix create contiguity W
capture spivregress dui ) police (
display "RC_REV=" _rc
capture spivregress dui (police = elect) (nondui = elect)
display "RC_TWO=" _rc
capture spivregress dui nondui (police = elect), dvarlag(W) ivarlag(W: police)
display "RC_ENDIV=" _rc
spregress dui nondui, gs2sls dvarlag(W)
capture spivregress
display "RC_XREPLAY=" _rc
capture spregress, ml
display "RC_REPOPT=" _rc
spregress, level(90)
matrix T = r(table)
display "REP_CRIT=" %12.8f T[8, 1]
regress dui nondui
capture spregress
display "RC_STALE=" _rc
clear
set obs 4
gen id = cond(_n <= 2, 1, 2)
gen t = cond(mod(_n, 2) == 1, 1, 2)
gen y = _n
gen x = _n * 2
xtset id t
spset id
capture spregress y x, gs2sls
display "RC_DUP=" _rc
'
  res <- run_manual_example(code, data = c("dui_southern.dta", "dui_southern_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_REV"), "198")
  expect_equal(manual_tag(res, "RC_TWO"), "198")
  expect_equal(manual_tag(res, "RC_ENDIV"), "198")
  expect_equal(manual_tag(res, "RC_XREPLAY"), "301")
  expect_equal(manual_tag(res, "RC_REPOPT"), "198")
  expect_manual_num_approx(res, "REP_CRIT", qnorm(0.95), tol = 1e-6)
  expect_equal(manual_tag(res, "RC_STALE"), "301")
  expect_equal(manual_tag(res, "RC_DUP"), "459")
})

test_that("spregress ml handles high spatial autocorrelation without grid boundary lock-up", {
  code <- '
clear
set seed 12345
set obs 30
gen id = _n
gen double x = rnormal()
gen double y_hi = .
spset id
mata:
  n = 30
  W = J(n, n, 0)
  for (i = 1; i <= n; i++) {
    prev = (i == 1 ? n : i - 1)
    nxt  = (i == n ? 1 : i + 1)
    W[i, prev] = 0.5
    W[i, nxt]  = 0.5
  }
  ids = (1::n)
  x = st_data(., "x")
  eps = rnormal(n, 1, 0, 0.1)
  u = luinv(I(n) + 0.3 * W) * eps
  y = luinv(I(n) - 0.97 * W) * (1 :+ 2 * x + u)
  st_store(., "y_hi", y)
end
spmatrix spfrommata W = W ids, normalize(spectral) replace
spregress y_hi x, ml dvarlag(W) errorlag(W)
display "HI_LL=" %18.6f e(ll)
display "HI_WY=" %18.8f _b[W:y_hi]
display "HI_WE=" %18.8f _b[W:e.y_hi]
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "HI_LL")))
  expect_true(manual_num(res, "HI_WY") > 0.90)
  expect_true(is.finite(manual_num(res, "HI_WE")))
})

test_that("spregress rejects weights, expands wildcards/ranges, rejects bad/dup lags, and keeps active dup coefs", {
  code <- '
use dui_southern.dta, clear
spset
spmatrix create contiguity W
capture spregress dui nondui [aw=vehicles], gs2sls dvarlag(W)
display "RC_WT=" _rc
capture spregress dui nondui, gs2sls dvarlag(W: nondui)
display "RC_DVCOLON=" _rc
capture spregress dui nondui, gs2sls errorlag(W: nondui)
display "RC_ELCOLON=" _rc
capture spregress dui nondui, gs2sls dvarlag(W) dvarlag(W)
display "RC_DVDUP=" _rc
capture spregress dui nondui, gs2sls errorlag(W) errorlag(W)
display "RC_ELDUP=" _rc
spregress du nondu-vehicles, gs2sls dvarlag(W)
display "CANON_DEP=" e(depvar)
display "CANON_WY=" %18.8f _b[W:dui]
display "CANON_ND=" %18.8f _b[nondui]
spregress dui nondui nondui, gs2sls dvarlag(W) ivarlag(W: nondui nondui)
display "DUP_B=" %18.8f _b[nondui]
display "DUP_SE=" %18.8f _se[nondui]
'
  res <- run_manual_example(code, data = c("dui_southern.dta", "dui_southern_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC_WT"), "101")
  expect_equal(manual_tag(res, "RC_DVCOLON"), "198")
  expect_equal(manual_tag(res, "RC_ELCOLON"), "198")
  expect_equal(manual_tag(res, "RC_DVDUP"), "198")
  expect_equal(manual_tag(res, "RC_ELDUP"), "198")
  expect_equal(manual_tag(res, "CANON_DEP"), "dui")
  expect_true(is.finite(manual_num(res, "CANON_WY")))
  expect_true(is.finite(manual_num(res, "CANON_ND")))
  expect_true(is.finite(manual_num(res, "DUP_B")) && manual_num(res, "DUP_B") != 0)
  expect_true(is.finite(manual_num(res, "DUP_SE")) && manual_num(res, "DUP_SE") > 0)
})
