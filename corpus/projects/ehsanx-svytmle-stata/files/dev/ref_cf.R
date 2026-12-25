# =====================================================================
# ref_cf.R -- EXECUTABLE SPECIFICATION of svytmle's primary estimator
#             svytmle(..., learners = "SL.glm", arms = "cf")
#
# Pure base-R reference implementation written as a line-by-line blueprint
# for the Stata/Mata port. No package code is called: no survey, no tmle,
# no SuperLearner, and (by default) not even stats::glm / glm.fit -- every
# fit is the explicit IRLS (= Newton-Raphson for the canonical logit link)
# in ref_irls() below, which replicates stats::glm.fit's start values,
# working weights, deviance stopping rule and NA-coefficient handling.
# (fit_engine = "glm.fit" swaps in stats::glm.fit for cross-checking.)
#
# Certified against svytmle 0.1.2 / tmle 2.1.1 / survey 4.4-8 /
# SuperLearner 2.0-29 by dev/check_ref_vs_svytmle.R (<= 1e-9 absolute on
# b, se, df, lcl, ucl and the RR/OR rows, given the same fold vector).
# The numbered steps [S1]..[S9] match dev/SPEC.md.
#
# Only base R is used: stats::qt, stats::plogis/qlogis are base-R stats.
# =====================================================================

# ---------------------------------------------------------------------
# R's binomial-family primitives, exactly as in R's C code
# (src/library/stats/src/family.c: logit_linkinv, logit_mu_eta,
#  binomial_dev_resids). THRESH = 30, MTHRESH = -30, DBL_EPSILON = 2^-52.
# ---------------------------------------------------------------------
.DBL_EPS <- .Machine$double.eps
ref_linkinv_logit <- function(eta) {
  tmp <- ifelse(eta < -30, .DBL_EPS, ifelse(eta > 30, 1 / .DBL_EPS, exp(eta)))
  tmp / (1 + tmp)
}
ref_mueta_logit <- function(eta) {
  opexp <- 1 + exp(eta)
  ifelse(eta > 30 | eta < -30, .DBL_EPS, exp(eta) / (opexp * opexp))
}
ref_linkfun_logit <- function(mu) log(mu / (1 - mu))
.ylogy <- function(y, mu) ifelse(y != 0, y * log(y / mu), 0)
ref_devres_binom <- function(y, mu, wt) 2 * wt * (.ylogy(y, mu) + .ylogy(1 - y, 1 - mu))

# ---------------------------------------------------------------------
# Weighted least squares with in-order collinearity dropping.
# Solves (X'WX) b = X'Wz on the columns that are not (numerically) linear
# combinations of EARLIER kept columns; dropped columns get coefficient 0
# (R: glm.fit returns NA for an aliased column, predict() ignores it, and
#  tmle sets an NA epsilon to 0 -- all equivalent to a 0 coefficient).
# Column k is dropped when its residual sum of squares after projection on
# the kept earlier columns is <= tol * its own sum of squares (tol = 1e-13
# on the squared scale ~ R's dqrdc2 tol 1e-11 on the column-norm scale; it
# only matters for exact/structural collinearity, e.g. an all-zero dummy or
# a dummy set that sums to the intercept in a training fold).
# Mata: cross(X, w, X) / cross(X, w, z), then the same in-order test, then
# cholsolve() on the kept block.
# ---------------------------------------------------------------------
ref_wls <- function(X, z, w, tol = 1e-13) {
  X <- as.matrix(X)
  A <- crossprod(X, X * w)              # X'WX
  b <- crossprod(X, z * w)              # X'Wz
  p <- ncol(X); keep <- logical(p)
  for (k in seq_len(p)) {
    akk <- A[k, k]
    if (!(akk > 0)) next                # all-zero (weighted) column
    K <- which(keep)
    rkk <- if (length(K)) akk - drop(A[k, K, drop = FALSE] %*% solve(A[K, K, drop = FALSE], A[K, k])) else akk
    if (rkk > tol * akk) keep[k] <- TRUE
  }
  coef <- numeric(p)
  if (any(keep)) {
    Ak <- A[keep, keep, drop = FALSE]
    R  <- chol(Ak)                      # Ak = R'R
    coef[keep] <- backsolve(R, forwardsolve(t(R), b[keep]))
  }
  list(coef = coef, keep = keep)
}

# ---------------------------------------------------------------------
# ref_irls(): replica of stats::glm.fit (R 4.5) for family binomial(logit)
# or gaussian(identity), with prior weights w and an offset.
#   start: binomial mustart = (w*y + 0.5)/(w + 1), eta = logit(mustart)
#          gaussian mustart = y, eta = y
#   loop iter = 1..maxit:
#     good = w > 0 & mu.eta(eta) != 0
#     z  = (eta - offset) + (y - mu)/mu.eta          (working response)
#     ww = w * mu.eta^2 / V(mu)                      (working weights)
#     beta = WLS(z ~ X, ww) ; eta = X beta + offset ; mu = linkinv(eta)
#     dev = sum(dev.resids(y, mu, w))
#     if !finite(dev): halve the step toward the previous beta (glm.fit)
#     STOP when |dev - devold| / (|dev| + 0.1) < epsilon (default 1e-8)
#   R's glm.fit stops after maxit = 25 iterations with a warning
#   ("algorithm did not converge") and RETURNS the last iterate.
# epsilon / maxit = glm.control() defaults (1e-8, 25) reproduce R exactly;
# epsilon = 0, maxit = 100 gives the fully converged MLE (used only to
# measure R's own convergence slack).
# ---------------------------------------------------------------------
ref_irls <- function(X, y, w = rep(1, length(y)), offset = rep(0, length(y)),
                     family = c("binomial", "gaussian"), epsilon = 1e-8, maxit = 25L) {
  family <- match.arg(family)
  X <- as.matrix(X); n <- length(y)
  if (family == "binomial") {
    linkinv <- ref_linkinv_logit; mu.eta <- ref_mueta_logit
    variance <- function(mu) mu * (1 - mu)
    devres  <- ref_devres_binom
    mustart <- (w * y + 0.5) / (w + 1)
    eta <- ref_linkfun_logit(mustart)
  } else {
    linkinv <- function(eta) eta; mu.eta <- function(eta) rep(1, length(eta))
    variance <- function(mu) rep(1, length(mu))
    devres  <- function(y, mu, wt) wt * (y - mu)^2
    eta <- y
  }
  mu <- linkinv(eta)
  devold <- sum(devres(y, mu, w))
  coefold <- NULL; coef <- rep(0, ncol(X)); conv <- FALSE; iter <- 0L
  for (iter in seq_len(maxit)) {
    me   <- mu.eta(eta)
    good <- (w > 0) & (me != 0)
    z    <- (eta - offset)[good] + (y - mu)[good] / me[good]
    ww   <- w[good] * me[good]^2 / variance(mu)[good]
    fit  <- ref_wls(X[good, , drop = FALSE], z, ww)
    coef <- fit$coef
    eta  <- drop(X %*% coef) + offset
    mu   <- linkinv(eta)
    dev  <- sum(devres(y, mu, w))
    while (!is.finite(dev) && !is.null(coefold)) {      # glm.fit step halving
      coef <- (coef + coefold) / 2
      eta  <- drop(X %*% coef) + offset; mu <- linkinv(eta)
      dev  <- sum(devres(y, mu, w))
    }
    if (abs(dev - devold) / (abs(dev) + 0.1) < epsilon) { conv <- TRUE; break }
    devold <- dev; coefold <- coef
  }
  list(coef = coef, keep = fit$keep, converged = conv, iter = iter, dev = dev)
}

# stats::glm.fit wrapper (cross-check engine; NA coefficients -> 0)
.glmfit_engine <- function(X, y, w, offset, family) {
  fam <- if (family == "binomial") stats::binomial() else stats::gaussian()
  f <- suppressWarnings(stats::glm.fit(x = X, y = y, weights = w, offset = offset,
                                       family = fam, intercept = TRUE))
  cf <- f$coefficients; keep <- !is.na(cf); cf[is.na(cf)] <- 0
  list(coef = cf, keep = keep, converged = f$converged, iter = f$iter)
}

ref_fit <- function(X, y, w, family, engine = c("irls", "glm.fit", "irls_full")) {
  engine <- match.arg(engine)
  off <- rep(0, length(y))
  switch(engine,
    irls      = ref_irls(X, y, w, off, family),
    irls_full = ref_irls(X, y, w, off, family, epsilon = 0, maxit = 100L),
    glm.fit   = .glmfit_engine(X, y, w, off, family))
}
ref_predict <- function(coef, Xnew, family) {
  eta <- drop(as.matrix(Xnew) %*% coef)
  if (family == "binomial") ref_linkinv_logit(eta) else eta
}

# ---------------------------------------------------------------------
# [S0] covariate encoding = svytmle:::.prepare_engine_input
#   covdf <- droplevels(data[dom, covariates]); mm <- model.matrix(~ ., covdf)[, -1]
#   (treatment contrasts: one indicator per non-reference level, reference =
#    FIRST level present in the domain; logical x -> column xTRUE; character
#    -> factor with sort()ed levels; ORDERED factors get contr.poly columns,
#    NOT indicators). Returned full-length, NA outside the domain.
# ---------------------------------------------------------------------
ref_encode <- function(data, covariates, inpop = NULL) {
  dom <- if (is.null(inpop)) seq_len(nrow(data)) else which(inpop)
  covdf <- droplevels(data[dom, covariates, drop = FALSE])
  mm <- stats::model.matrix(~ ., data = covdf)[, -1, drop = FALSE]
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  X <- matrix(NA_real_, nrow(data), ncol(mm), dimnames = list(NULL, colnames(mm)))
  X[dom, ] <- mm
  X
}

# ---------------------------------------------------------------------
# [S3] fold assignment (for completeness; certification INJECTS folds).
# Replicates svytmle:::make_cf_folds given R's RNG; a Stata port cannot
# reproduce R's sample() stream, so this is the algorithm, not the stream.
# ---------------------------------------------------------------------
ref_make_folds <- function(strata_d, psu_d, V = 5L) {
  ucl <- paste(strata_d, psu_d, sep = "\r")
  key <- unique(data.frame(strata = strata_d, cluster = psu_d, ucl = ucl,
                           stringsAsFactors = FALSE))         # first-appearance order
  key <- key[order(key$strata), ]                              # stable sort by stratum
  min_psu <- min(tapply(key$ucl, key$strata, length))
  V_eff <- max(2L, min(as.integer(V), as.integer(min_psu)))
  key$fold <- stats::ave(seq_len(nrow(key)), key$strata,       # strata in factor-level order
                         FUN = function(ix) sample(rep_len(1:V_eff, length(ix))))
  key$fold[match(ucl, key$ucl)]
}

# ---------------------------------------------------------------------
# [S7] design (co)variance of Hajek domain means of the columns of E.
# Stratified, with-replacement first-stage (ultimate-cluster) linearization,
# replicating survey::svymean(~e, subset(svydesign(ids=~psu, strata=~strata,
#   weights=~w, nest=TRUE), inpop)) under survey 4.4-8 defaults
#   (lonely.psu = "fail", adjust.domain.lonely = FALSE, no FPC):
#   z_i  = w_i (e_i - ebar_w) / sum_dom(w)            (domain rows only)
#   t_hj = sum_{i in PSU (h,j)} z_i                   (0 for a PSU with no domain rows)
#   n_h  = number of PSUs of stratum h in the FULL design (zero-domain PSUs COUNT)
#   V    = sum_{h with >=1 domain row} n_h/(n_h-1) sum_{j=1..n_h} (t_hj - tbar_h)(..)'
#          tbar_h = sum_j t_hj / n_h   (mean over ALL n_h PSUs, zeros included)
#   df   = #distinct (stratum, PSU) pairs among domain rows with w != 0
#          - #distinct strata among domain rows with w != 0     (survey::degf)
# E: n_dom x p matrix (rows in domain order); strata, psu, w full length.
# ---------------------------------------------------------------------
ref_design_cov <- function(E, strata, psu, w, dom) {
  E <- as.matrix(E)
  wd <- w[dom]; sw <- sum(wd)
  ebar <- colSums(E * wd) / sw
  Z <- sweep(E, 2, ebar) * wd / sw
  pkey_full <- paste(strata, psu, sep = "\r")
  sd_ <- strata[dom]; pk <- pkey_full[dom]
  p <- ncol(E); V <- matrix(0, p, p)
  for (h in unique(sd_)) {
    n_h <- length(unique(pkey_full[strata == h]))          # FULL-design PSU count
    ih  <- which(sd_ == h)
    T   <- rowsum(Z[ih, , drop = FALSE], pk[ih], reorder = FALSE)  # domain PSU totals
    m   <- nrow(T)                                          # PSUs with >=1 domain row
    tbar <- colSums(T) / n_h
    C <- crossprod(sweep(T, 2, tbar)) + (n_h - m) * tcrossprod(tbar)  # zero-total PSUs
    V <- V + n_h / (n_h - 1) * C
  }
  inset <- wd != 0
  df <- length(unique(pk[inset])) - length(unique(sd_[inset]))
  list(V = V, df = df, mean = ebar)
}

# ---------------------------------------------------------------------
# [S5] scalar-decoupled Newton-Raphson for the two-parameter fluctuation
#   maximise sum wn [Y* log p + (1-Y*) log(1-p)],
#   p = expit(off + e0 H0 + e1 H1).  H0 = (1-A)/g0den, H1 = A/g1den have
#   DISJOINT support, so the Hessian is diagonal and e0, e1 solve two
#   independent 1-D problems:  e_k <- e_k + U_k / I_k,
#   U_k = sum wn H_k (Y* - p),  I_k = sum wn H_k^2 p (1-p).
# start = "zero": e = 0, iterate to |step| < tol (fully converged MLE).
# start = "glm" : replicate glm.fit exactly (mustart start + deviance stop) --
#   that is just ref_irls() on X = [H0 H1] with the offset.
# ---------------------------------------------------------------------
ref_newton_eps <- function(ystar, off, H0, H1, wn, tol = 1e-13, maxit = 100L) {
  e <- c(0, 0); it <- 0L
  for (it in seq_len(maxit)) {
    p  <- stats::plogis(off + e[1] * H0 + e[2] * H1)
    U  <- c(sum(wn * H0 * (ystar - p)), sum(wn * H1 * (ystar - p)))
    I  <- c(sum(wn * H0^2 * p * (1 - p)), sum(wn * H1^2 * p * (1 - p)))
    st <- ifelse(I > 0, U / I, 0)
    e  <- e + st
    if (max(abs(st)) < tol * (1 + max(abs(e)))) break
  }
  list(eps = e, iter = it)
}

# =====================================================================
# ref_cf(): the primary cross-fitted arm.
#   y, a        : numeric, full length (values outside the domain ignored)
#   X           : covariate design matrix (full length, already encoded, see ref_encode)
#   strata, psu, w : full-sample design columns (raw survey weights)
#   inpop       : logical full length, or NULL (= whole sample)
#   fold        : integer fold per IN-DOMAIN row (domain row order)
#   targeting   : "irls"   = glm.fit-replica Newton (reproduces R to ~1e-15)
#                 "newton" = Newton from 0 to full convergence
#   fit_engine  : "irls" (glm.fit replica, default) | "glm.fit" | "irls_full"
# =====================================================================
ref_cf <- function(y, a, X, strata, psu, w, inpop = NULL, fold,
                   gbound_oof = 0.05,
                   nuisance_weights = c("unweighted", "survey"),
                   family = c("binomial", "gaussian"),
                   level = 0.95,
                   targeting = c("irls", "newton"),
                   fit_engine = c("irls", "glm.fit", "irls_full"),
                   rr_eps = 1e-6) {
  nuisance_weights <- match.arg(nuisance_weights); family <- match.arg(family)
  targeting <- match.arg(targeting); fit_engine <- match.arg(fit_engine)
  X <- as.matrix(X)

  # ---- [S1] domain -------------------------------------------------------
  dom <- if (is.null(inpop)) seq_along(y) else which(inpop)
  n   <- length(dom)
  Y <- y[dom]; A <- a[dom]; W <- X[dom, , drop = FALSE]
  wd <- w[dom]; sd_ <- strata[dom]; pd <- psu[dom]
  stopifnot(length(fold) == n)
  # R does NOT stop on these; it silently returns NaN (constant Y: tmle's
  # ab = range(Y) has diff 0) or a meaningless fit (constant A = 0: tmle
  # replaces A by 1s). The port should error. See SPEC.md E1/E2.
  if (length(unique(Y)) < 2 && family == "binomial") stop("outcome is constant on the domain")
  if (family == "gaussian" && diff(range(Y)) == 0) stop("outcome is constant on the domain")
  if (length(unique(A)) < 2) stop("treatment is constant on the domain")

  # ---- [S2] nuisance design matrices (intercept first, as model.matrix) -----
  XQ  <- cbind(1, A, W)          # Q: Y ~ A + W
  XQ1 <- cbind(1, 1, W)          # predict at A = 1
  XQ0 <- cbind(1, 0, W)          # predict at A = 0
  Xg  <- cbind(1, W)             # g: A ~ W

  # ---- [S4] out-of-fold nuisance predictions ------------------------------
  pkey <- paste(sd_, pd, sep = "\r")
  m_h  <- tapply(pkey, sd_, function(x) length(unique(x)))  # domain PSUs per stratum
  Q1o <- Q0o <- g1o <- numeric(n)
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    if (nuisance_weights == "survey") {
      m_tr <- tapply(pkey[tr], sd_[tr], function(x) length(unique(x)))
      s    <- as.character(sd_[tr])
      wt   <- wd[tr] * as.numeric(m_h[s] / m_tr[s])
      wt   <- wt / mean(wt)                               # mean 1 over training rows
    } else wt <- rep(1, length(tr))
    qf <- ref_fit(XQ[tr, , drop = FALSE], Y[tr], wt, family, fit_engine)
    gf <- ref_fit(Xg[tr, , drop = FALSE], A[tr], wt, "binomial", fit_engine)
    Q1o[ho] <- ref_predict(qf$coef, XQ1[ho, , drop = FALSE], family)
    Q0o[ho] <- ref_predict(qf$coef, XQ0[ho, , drop = FALSE], family)
    g1o[ho] <- ref_predict(gf$coef, Xg[ho, , drop = FALSE], "binomial")
  }
  g1o <- pmin(pmax(g1o, gbound_oof), 1 - gbound_oof)
  if (family == "binomial") {
    Q0o <- pmin(pmax(Q0o, 1e-3), 1 - 1e-3)
    Q1o <- pmin(pmax(Q1o, 1e-3), 1 - 1e-3)
  }

  # ---- [S5] tmle 2.1.1 targeting (tmle(Y, A, W, Q = cbind(Q0o, Q1o), g1W = g1o,
  #           obsWeights = w, family)) ----------------------------------------
  wn <- wd / sum(wd) * n                                  # obsWeights normalisation
  gb <- 5 / sqrt(n) / log(n)                              # default gbound (Delta = 1)
  g1den <- pmax(g1o, gb)                                  # .bound(g1W, c(gb, 1))
  g0den <- pmax(1 - g1o, gb)                              # .bound(1 - g1W, c(gb, 1))
  if (family == "binomial") {
    ab <- c(0, 1)                                         # range(Y) (needs both 0 and 1)
  } else {
    ab <- range(Y)                                        # .initStage1 maptoYstar
    Qb <- ab + 0.01 * c(-abs(ab[1]), abs(ab[2]))          # Qbounds = range(Y) +/- 1%
    Q0o_t <- pmin(pmax(Q0o, Qb[1]), Qb[2]); Q1o_t <- pmin(pmax(Q1o, Qb[1]), Qb[2])
  }
  if (family == "binomial") { Q0s <- Q0o; Q1s <- Q1o } else {
    Q0s <- (Q0o_t - ab[1]) / diff(ab); Q1s <- (Q1o_t - ab[1]) / diff(ab)
  }
  Ystar <- (Y - ab[1]) / diff(ab)
  Q0s <- pmin(pmax(Q0s, 1 - 0.9995), 0.9995)              # Qbounds = c(alpha, 1-alpha)
  Q1s <- pmin(pmax(Q1s, 1 - 0.9995), 0.9995)
  L0 <- stats::qlogis(Q0s); L1 <- stats::qlogis(Q1s)
  LA <- (1 - A) * L0 + A * L1                             # logit Q(A,W)
  H0 <- (1 - A) / g0den; H1 <- A / g1den
  eps_irls <- ref_irls(cbind(H0, H1), Ystar, wn, offset = LA, family = "binomial")$coef
  eps_newt <- ref_newton_eps(Ystar, LA, H0, H1, wn)$eps
  eps <- if (targeting == "irls") eps_irls else eps_newt
  Q0star <- stats::plogis(L0 + eps[1] / g0den) * diff(ab) + ab[1]
  Q1star <- stats::plogis(L1 + eps[2] / g1den) * diff(ab) + ab[1]

  # ---- [S6] estimates + EIF (svytmle:::.eif_from_tmle; RAW weights) -----
  psi1 <- sum(Q1star * wd) / sum(wd)
  psi0 <- sum(Q0star * wd) / sum(wd)
  psi  <- sum((Q1star - Q0star) * wd) / sum(wd)
  QAs  <- ifelse(A == 1, Q1star, Q0star)
  Hc   <- A / g1den - (1 - A) / g0den
  eif  <- Hc * (Y - QAs) + (Q1star - Q0star) - psi
  eif1 <- (A / g1den) * (Y - Q1star) + Q1star - psi1
  eif0 <- ((1 - A) / g0den) * (Y - Q0star) + Q0star - psi0

  # ---- [S7] design SE + df ----------------------------------------------
  dv  <- ref_design_cov(cbind(eif), strata, psu, w, dom)
  se  <- sqrt(dv$V[1, 1]); df <- dv$df
  crit <- stats::qt(1 - (1 - level) / 2, max(1, df))
  # ---- [S8] RR / OR by the delta method (svytmle::delta_rr_or) -----------
  dv2 <- ref_design_cov(cbind(eif1, eif0), strata, psu, w, dom)
  Sig <- dv2$V
  mk <- function(log_est, grad) {
    se_l <- sqrt(max(drop(crossprod(grad, Sig %*% grad)), 0))
    c(est = exp(log_est), log_est = log_est, se_log = se_l,
      lo = exp(log_est - crit * se_l), hi = exp(log_est + crit * se_l))
  }
  if (family == "binomial") {
    p1 <- min(max(psi1, rr_eps), 1 - rr_eps); p0 <- min(max(psi0, rr_eps), 1 - rr_eps)
    rr <- mk(log(p1) - log(p0), c(1 / p1, -1 / p0))
    or <- mk(stats::qlogis(p1) - stats::qlogis(p0), c(1 / (p1 * (1 - p1)), -1 / (p0 * (1 - p0))))
  } else {
    rr <- if (psi1 > 0 && psi0 > 0) mk(log(psi1) - log(psi0), c(1 / psi1, -1 / psi0)) else NULL
    or <- NULL
  }

  list(b = psi, se = se, df = df, lcl = psi - crit * se, ucl = psi + crit * se,
       rr = rr, or = or, psi1 = psi1, psi0 = psi0,
       eps = eps, eps_irls = eps_irls, eps_newton = eps_newt,
       gbound_tmle = gb, g1o = g1o, Q0o = Q0o, Q1o = Q1o,
       Q0star = Q0star, Q1star = Q1star,
       eif = eif, eif1 = eif1, eif0 = eif0, Sigma = Sig,
       V_eff = length(unique(fold)), n_dom = n)
}
