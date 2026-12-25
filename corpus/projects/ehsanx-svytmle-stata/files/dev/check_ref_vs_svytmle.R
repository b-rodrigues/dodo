# =====================================================================
# check_ref_vs_svytmle.R -- certify dev/ref_cf.R against the installed
# svytmle (arms = "cf", learners = "SL.glm") with INJECTED folds.
#
#   Rscript dev/check_ref_vs_svytmle.R   (needs R svytmle 0.1.2; see dev/SPEC.md)
#
# Fold injection: set.seed(s); f <- svytmle:::make_cf_folds(strata_dom, psu_dom, V)
#                 set.seed(s); fit <- svytmle::svytmle(...)
# (make_cf_folds is the FIRST RNG consumer inside svytmle(arms = "cf"), so the
#  two calls see the same stream; verified below through g_cf, which is the
#  out-of-fold propensity vector and differs if any fold differs.)
# =====================================================================
suppressPackageStartupMessages({ library(svytmle); library(survey); library(tmle) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "ref_cf.R"))
options(width = 200)
cat("svytmle", format(packageVersion("svytmle")), "| tmle", format(packageVersion("tmle")),
    "| survey", format(packageVersion("survey")), "| SuperLearner",
    format(packageVersion("SuperLearner")), "|", R.version.string, "\n\n")

# ---------------------------------------------------------------- data ----
mk_nhanes <- function(H = 15L, J = 3L, n0 = 40L, seed = 101L, gaussian = FALSE) {
  set.seed(seed)
  stratum <- rep(seq_len(H), each = J * n0)
  psu     <- rep(rep(seq_len(J), each = n0), H)           # ids REPEAT across strata
  N <- length(stratum); pid <- (stratum - 1L) * J + psu
  u   <- rnorm(H * J, 0, 0.4)[pid]
  age <- round(runif(N, 18, 80)); sex <- rbinom(N, 1, 0.5)
  race <- factor(sample(c("Mexican", "OtherHisp", "White", "Black", "Other"), N, TRUE,
                        prob = c(.15, .10, .40, .20, .15)))
  bmi <- rnorm(N, 28 + u, 5)
  A <- rbinom(N, 1, plogis(-1 + 0.03 * (age - 50) + 0.5 * (race == "Black") + 0.05 * (bmi - 28) + u))
  Y <- if (gaussian) 5 + 2 * A + 0.05 * age + 0.1 * bmi + u + rnorm(N)
       else rbinom(N, 1, plogis(-1.2 + 0.6 * A + 0.02 * (age - 50) + 0.3 * sex - 0.3 * (race == "White") + u))
  wt <- round(runif(H * J, 2000, 30000))[pid] * runif(N, 0.6, 1.4)
  d <- data.frame(stratum, psu, wt, age, sex, race, bmi, A, Y)
  # domain C2: adults >= 30, and PSU (3,2) has NO in-domain rows
  d$cond  <- d$age >= 30 & !(d$stratum == 3 & d$psu == 2)
  # domain C2b: stratum 5 keeps ONE domain PSU, stratum 7 leaves the domain
  # entirely, race level "Other" is absent from the domain (droplevels)
  d$cond2 <- d$age >= 25 & !(d$stratum == 5 & d$psu %in% 2:3) & d$stratum != 7 &
             d$race != "Other"
  d
}
mk_small <- function(seed = 404L) {        # C4: n = 80, 10 PSUs, unique ids
  set.seed(seed)
  J <- c(3L, 2L, 3L, 2L); n0 <- 8L
  stratum <- rep(rep(1:4, J), each = n0); cluster <- rep(seq_len(sum(J)), each = n0)
  N <- length(stratum)
  x1 <- rnorm(N); x2 <- rnorm(N)
  A <- rbinom(N, 1, plogis(0.2 + 1.6 * x1))
  Y <- rbinom(N, 1, plogis(-0.3 + 0.8 * A + 0.5 * x1 + 0.4 * x2))
  weight <- rep(runif(sum(J), 5, 40), each = n0)
  data.frame(stratum, cluster, weight, x1, x2, A, Y)
}
mk_2psu <- function(seed = 505L) {         # C5: 8 strata x exactly 2 PSUs, high-CV weights
  set.seed(seed)
  H <- 8L; J <- 2L; n0 <- 50L
  stratum <- rep(seq_len(H), each = J * n0); cluster <- rep(seq_len(H * J), each = n0)
  N <- length(stratum)
  x1 <- rnorm(N); x2 <- rnorm(N); x3 <- rbinom(N, 1, 0.4)
  f  <- factor(sample(c("lo", "mid", "hi"), N, TRUE))
  A <- rbinom(N, 1, plogis(-0.3 + 0.7 * x1 - 0.4 * x3 + 0.3 * (f == "hi")))
  Y <- rbinom(N, 1, plogis(-0.8 + 0.7 * A + 0.4 * x1 + 0.3 * x2 + 0.2 * (f == "mid")))
  weight <- exp(rnorm(N, 3, 1.2))
  data.frame(stratum, cluster, weight, x1, x2, x3, f, A, Y)
}

# C7: a factor level that lives in ONE PSU -> the training fold that holds that
#     PSU out has an all-zero dummy column (R: NA coefficient, ignored by predict)
mk_rankdef <- function(seed = 606L) {
  d <- mk_2psu(seed)
  d$f2 <- factor(ifelse(d$cluster == 1L, "rare", sample(c("u", "v"), nrow(d), TRUE)),
                 levels = c("u", "v", "rare"))
  d
}
# C8: zero survey weights inside the domain: 15 scattered rows, and ALL rows of
#     PSU 3 (stratum 2) -> that PSU still counts in n_h but not in degf
mk_zerow <- function(seed = 707L) {
  d <- mk_2psu(seed)
  set.seed(seed + 1L)
  d$weight[sample(which(d$cluster > 3L), 15L)] <- 0
  d$weight[d$cluster == 3L] <- 0
  d
}

pop <- make_population("standard", "simple", truth_M = 1e4L)
sim <- draw_sample(pop, sample_seed = 7L)
nh  <- mk_nhanes()
nhg <- mk_nhanes(seed = 202L, gaussian = TRUE)
sm  <- mk_small()
p2  <- mk_2psu()

cases <- list(
  list(id = "C1",  dat = sim, ids = "cluster", str = "strata", wt = "weight", nest = FALSE,
       covs = c("L1", "L2", "L3", "L4"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 1L),
  list(id = "C1s", dat = sim, ids = "cluster", str = "strata", wt = "weight", nest = FALSE,
       covs = c("L1", "L2", "L3", "L4"), sub = NULL, nw = "survey", fam = "binomial", seed = 2L),
  list(id = "C2",  dat = nh, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = ~cond, nw = "unweighted", fam = "binomial", seed = 3L),
  list(id = "C2b", dat = nh, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = ~cond2, nw = "unweighted", fam = "binomial", seed = 4L),
  list(id = "C2w", dat = nh, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 5L),
  list(id = "C3",  dat = nh, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = ~cond, nw = "survey", fam = "binomial", seed = 3L),
  list(id = "C3b", dat = nh, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = ~cond2, nw = "survey", fam = "binomial", seed = 6L),
  list(id = "C4",  dat = sm, ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 7L),
  list(id = "C4s", dat = sm, ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2"), sub = NULL, nw = "survey", fam = "binomial", seed = 8L),
  list(id = "C5",  dat = p2, ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "x3", "f"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 9L),
  list(id = "C5s", dat = p2, ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "x3", "f"), sub = NULL, nw = "survey", fam = "binomial", seed = 10L),
  list(id = "C7",  dat = mk_rankdef(), ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "f2"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 13L),
  list(id = "C7s", dat = mk_rankdef(), ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "f2"), sub = NULL, nw = "survey", fam = "binomial", seed = 14L),
  list(id = "C8",  dat = mk_zerow(), ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "x3", "f"), sub = NULL, nw = "unweighted", fam = "binomial", seed = 15L),
  list(id = "C8s", dat = mk_zerow(), ids = "cluster", str = "stratum", wt = "weight", nest = FALSE,
       covs = c("x1", "x2", "x3", "f"), sub = NULL, nw = "survey", fam = "binomial", seed = 16L),
  list(id = "C6",  dat = nhg, ids = "psu", str = "stratum", wt = "wt", nest = TRUE,
       covs = c("age", "sex", "race", "bmi"), sub = ~cond, nw = "unweighted", fam = "gaussian", seed = 11L),
  list(id = "C6w", dat = sim, ids = "cluster", str = "strata", wt = "weight", nest = FALSE,
       covs = c("L1", "L2", "L3", "L4"), sub = NULL, nw = "unweighted", fam = "gaussian", seed = 12L,
       ytrans = function(d) { d$Y <- d$L1 + 0.5 * d$A + 0.3 * d$L2 + rnorm(nrow(d)) + 10; d })
)

mxd <- function(a, b) if (is.null(a) || is.null(b)) NA_real_ else max(abs(as.numeric(a) - as.numeric(b)))
V <- 5L
rows <- list(); extra <- list()
for (cs in cases) {
  d <- cs$dat
  if (!is.null(cs$ytrans)) { set.seed(99); d <- cs$ytrans(d) }
  des <- eval(bquote(svydesign(ids = ~.(as.name(cs$ids)), strata = ~.(as.name(cs$str)),
                               weights = ~.(as.name(cs$wt)), nest = .(cs$nest), data = d)))
  # ---- svytmle -------------------------------------------------------------
  wlog <- character(0)
  set.seed(cs$seed)
  fit <- withCallingHandlers(
    svytmle(des, outcome = "Y", treatment = "A", covariates = cs$covs, learners = "SL.glm",
            subset = cs$sub, arms = "cf", cf_folds = V, nuisance_weights = cs$nw, family = cs$fam),
    warning = function(w) { wlog <<- c(wlog, paste0("svytmle: ", conditionMessage(w))); invokeRestart("muffleWarning") })
  fr  <- fit$results[fit$results$method == "Fully-Aware-CF", ]
  rr_s <- riskratio(fit)
  or_s <- if (cs$fam == "binomial") oddsratio(fit) else NULL

  # ---- reference inputs ----------------------------------------------------
  strata <- d[[cs$str]]; psu <- d[[cs$ids]]; w <- d[[cs$wt]]
  inpop <- if (is.null(cs$sub)) NULL else eval(cs$sub[[2]], d)
  if (!is.null(inpop) && all(inpop)) inpop <- NULL
  dom <- if (is.null(inpop)) seq_len(nrow(d)) else which(inpop)
  X <- ref_encode(d, cs$covs, inpop)
  # encoding identical to svytmle's .prepare_engine_input (no RNG consumed)
  prep <- suppressMessages(svytmle:::.prepare_engine_input(des, "Y", "A", cs$covs,
                                                           subset = cs$sub, family = cs$fam))
  d_enc <- mxd(as.matrix(prep$obs[prep$rows, prep$wnames]), X[dom, , drop = FALSE])
  stopifnot(identical(prep$rows, dom), identical(colnames(X), prep$wnames))
  # ---- injected folds -----------------------------------------------------
  set.seed(cs$seed)
  fold <- svytmle:::make_cf_folds(strata[dom], psu[dom], V)
  set.seed(cs$seed)
  fold_ref <- ref_make_folds(strata[dom], psu[dom], V)     # the documented algorithm
  stopifnot(identical(as.integer(fold), as.integer(fold_ref)))
  fold <- as.integer(fold)

  r <- withCallingHandlers(
    ref_cf(d$Y, d$A, X, strata, psu, w, inpop = inpop, fold = fold,
           nuisance_weights = cs$nw, family = cs$fam),
    warning = function(w) { wlog <<- c(wlog, paste0("ref: ", conditionMessage(w))); invokeRestart("muffleWarning") })
  rN <- ref_cf(d$Y, d$A, X, strata, psu, w, inpop = inpop, fold = fold,
               nuisance_weights = cs$nw, family = cs$fam, targeting = "newton")
  rG <- ref_cf(d$Y, d$A, X, strata, psu, w, inpop = inpop, fold = fold,
               nuisance_weights = cs$nw, family = cs$fam, fit_engine = "glm.fit")
  rF <- ref_cf(d$Y, d$A, X, strata, psu, w, inpop = inpop, fold = fold,
               nuisance_weights = cs$nw, family = cs$fam, fit_engine = "irls_full",
               targeting = "newton")
  # ---- tmle's own epsilon on the ref's (identical) Q / g ----------------------
  tm <- suppressWarnings(suppressMessages(
    tmle::tmle(Y = d$Y[dom], A = d$A[dom], W = as.data.frame(X[dom, , drop = FALSE]),
               family = cs$fam, obsWeights = w[dom], Q = cbind(r$Q0o, r$Q1o), g1W = r$g1o)))
  rrv <- function(x) if (is.null(x)) NULL else c(x[["est"]], x[["se_log"]], x[["lo"]], x[["hi"]])
  srv <- function(x) if (is.null(x)) NULL else c(x$est, x$se_log, x$lo, x$hi)
  rows[[cs$id]] <- data.frame(
    case = cs$id, fam = substr(cs$fam, 1, 3), nw = substr(cs$nw, 1, 4),
    n_dom = r$n_dom, V_eff = r$V_eff, df = fr$df, gb_tmle = round(r$gbound_tmle, 4),
    n_gbind = sum(pmax(r$g1o, r$gbound_tmle) != r$g1o | pmax(1 - r$g1o, r$gbound_tmle) != 1 - r$g1o),
    d_b = mxd(r$b, fr$b), d_se = mxd(r$se, fr$se), d_df = mxd(r$df, fr$df),
    d_lcl = mxd(r$lcl, fr$lcl), d_ucl = mxd(r$ucl, fr$ucl),
    d_RR = mxd(rrv(r$rr), srv(rr_s)), d_OR = mxd(rrv(r$or), srv(or_s)),
    d_gcf = mxd(r$g1o, fit$g_cf), d_enc = d_enc,
    d_eps_irls = mxd(r$eps_irls, tm$epsilon), d_eps_newt = mxd(r$eps_newton, tm$epsilon),
    d_Qstar = mxd(cbind(r$Q0star, r$Q1star), tm$Qstar),
    newt_d_b = mxd(rN$b, fr$b), newt_d_se = mxd(rN$se, fr$se),
    glmfit_d_b = mxd(rG$b, fr$b), full_d_b = mxd(rF$b, fr$b), full_d_se = mxd(rF$se, fr$se),
    full_d_g = mxd(rF$g1o, fit$g_cf))
  if (length(wlog)) { tw <- table(wlog); cat(sprintf("  [%s] %dx %s\n", cs$id, as.integer(tw), names(tw)), sep = "") }
  extra[[cs$id]] <- list(d = d, des = des, r = r, inpop = inpop, dom = dom, X = X, fold = fold,
                         strata = strata, psu = psu, w = w, cs = cs, fit = fit, tm = tm)
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
fmt <- function(x) if (is.numeric(x)) ifelse(is.na(x), "NA", ifelse(abs(x - round(x)) == 0 & abs(x) > 0.5, format(x), formatC(x, format = "e", digits = 1))) else x
cat("\n==== (a) ref_cf (targeting = glm.fit-replica Newton/IRLS, nuisances = glm.fit-replica IRLS) vs svytmle ====\n")
main_cols <- c("case", "fam", "nw", "n_dom", "V_eff", "df", "gb_tmle", "n_gbind", "d_b", "d_se", "d_df",
               "d_lcl", "d_ucl", "d_RR", "d_OR", "d_gcf", "d_enc")
print(as.data.frame(lapply(tab[, main_cols], fmt)), row.names = FALSE)
cat("\n==== (b) targeting epsilon + variants (vs tmle's epsilon / vs svytmle b, se) ====\n")
var_cols <- c("case", "d_eps_irls", "d_eps_newt", "d_Qstar", "newt_d_b", "newt_d_se", "glmfit_d_b",
              "full_d_b", "full_d_se", "full_d_g")
print(as.data.frame(lapply(tab[, var_cols], fmt)), row.names = FALSE)
crit <- c("d_b", "d_se", "d_df", "d_lcl", "d_ucl", "d_RR", "d_OR", "d_gcf")
worst <- max(unlist(tab[, crit]), na.rm = TRUE)
cat(sprintf("\nWORST over primary columns (%s): %.3e  -> %s\n", paste(crit, collapse = ","), worst,
            if (worst <= 1e-9) "PASS (<= 1e-9)" else "FAIL"))
cat(sprintf("WORST |eps_irls - tmle eps| = %.3e ; WORST |eps_newton - tmle eps| = %.3e\n",
            max(tab$d_eps_irls), max(tab$d_eps_newt)))

# ---------------------------------------------------- semantics probes ---
cat("\n==== (c) domain-variance semantics probes ====\n")
for (id in c("C2", "C2b", "C8")) {
  e <- extra[[id]]
  inp <- if (is.null(e$inpop)) rep(TRUE, nrow(e$d)) else e$inpop
  dfull <- data.frame(s_ = e$strata, p_ = e$psu, w_ = e$w, .eif = 0, .inpop = inp)
  dfull$.eif[e$dom] <- e$r$eif
  des_f <- svydesign(ids = ~p_, strata = ~s_, weights = ~w_, nest = TRUE, data = dfull)
  sdes  <- subset(des_f, .inpop)
  se_survey <- as.numeric(SE(svymean(~.eif, sdes)))
  df_survey <- degf(sdes)
  # alternative: n_h = DOMAIN PSU count (what one might wrongly implement)
  alt <- local({
    wd <- e$w[e$dom]; z <- (e$r$eif - sum(e$r$eif * wd) / sum(wd)) * wd / sum(wd)
    pk <- paste(e$strata[e$dom], e$psu[e$dom]); sh <- e$strata[e$dom]; v <- 0
    for (h in unique(sh)) { t <- tapply(z[sh == h], pk[sh == h], sum); m <- length(t)
      if (m > 1) v <- v + m / (m - 1) * sum((t - mean(t))^2) }
    sqrt(v) })
  # alternative: subset the DATA (rows dropped) and rebuild the design
  se_data <- tryCatch(as.numeric(SE(svymean(~.eif, svydesign(ids = ~p_, strata = ~s_, weights = ~w_,
                                                       nest = TRUE, data = dfull[e$dom, ])))),
                      error = function(err) NA_real_)   # C2b: lonely PSU -> survey errors
  pos <- e$w[e$dom] != 0
  cat(sprintf("%s: se(ref)=%.12f se(svymean subset design)=%.12f |diff|=%.1e | se(n_h=domain PSUs)=%.12f | se(subset DATA)=%.12f\n",
              id, e$r$se, se_survey, abs(e$r$se - se_survey), alt, se_data))
  cat(sprintf("     df(ref)=%d degf(subset)=%d | full design: PSUs=%d strata=%d degf=%d | domain: PSUs=%d strata=%d | domain w>0: PSUs=%d strata=%d\n",
              e$r$df, df_survey, length(unique(paste(e$strata, e$psu))), length(unique(e$strata)), degf(des_f),
              length(unique(paste(e$strata[e$dom], e$psu[e$dom]))), length(unique(e$strata[e$dom])),
              length(unique(paste(e$strata[e$dom], e$psu[e$dom])[pos])), length(unique(e$strata[e$dom][pos]))))
}

cat("\n==== (d) SL.glm (SuperLearner, single learner) == plain glm? ====\n")
for (id in c("C2", "C5")) {
  e <- extra[[id]]; dom <- e$dom; Wd <- as.data.frame(e$X[dom, , drop = FALSE])
  tr <- which(e$fold != 1); ho <- which(e$fold == 1)
  XA <- data.frame(A = e$d$A[dom], Wd); Xa1 <- data.frame(A = 1, Wd)
  set.seed(1)
  qf <- svytmle:::.sl(e$d$Y[dom][tr], XA[tr, ], NULL, "SL.glm", binomial())
  gf <- svytmle:::.sl(e$d$A[dom][tr], Wd[tr, , drop = FALSE], NULL, "SL.glm", binomial())
  g_glm <- predict(glm(A ~ ., data = data.frame(A = e$d$A[dom][tr], Wd[tr, , drop = FALSE]),
                       family = binomial()), newdata = Wd[ho, , drop = FALSE], type = "response")
  q_glm <- predict(glm(Y ~ ., data = data.frame(Y = e$d$Y[dom][tr], XA[tr, ]), family = binomial()),
                   newdata = Xa1[ho, ], type = "response")
  XQ1 <- cbind(1, 1, as.matrix(Wd)); Xg <- cbind(1, as.matrix(Wd))
  q_irls <- ref_predict(ref_irls(cbind(1, as.matrix(XA))[tr, ], e$d$Y[dom][tr])$coef, XQ1[ho, ], "binomial")
  g_irls <- ref_predict(ref_irls(Xg[tr, ], e$d$A[dom][tr])$coef, Xg[ho, ], "binomial")
  cat(sprintf("%s fold1: |SL-glm| Q1 %.1e g %.1e | |ref_irls-glm| Q1 %.1e g %.1e\n", id,
              mxd(qf(Xa1[ho, ]), q_glm), mxd(gf(Wd[ho, , drop = FALSE]), g_glm),
              mxd(q_irls, q_glm), mxd(g_irls, g_glm)))
}

cat("\n==== (e) tmle internals on one case (C4: small n, lower g-bound binds) ====\n")
e <- extra[["C4"]]
cat(sprintf("n=%d  gbound(tmle)=%.6f  tm$gbound=%s  g$bound=%s  #rows where bound binds=%d\n",
            e$r$n_dom, e$r$gbound_tmle, paste(signif(e$tm$gbound, 7), collapse = ","),
            paste(signif(e$tm$g$bound, 7), collapse = ","),
            sum(pmax(e$r$g1o, e$r$gbound_tmle) != e$r$g1o | pmax(1 - e$r$g1o, e$r$gbound_tmle) != 1 - e$r$g1o)))
cat(sprintf("eps tmle = (%.15g, %.15g)\neps irls = (%.15g, %.15g)\neps newt = (%.15g, %.15g)\n",
            e$tm$epsilon[1], e$tm$epsilon[2], e$r$eps_irls[1], e$r$eps_irls[2],
            e$r$eps_newton[1], e$r$eps_newton[2]))

cat("\n==== (f) gaussian: tmle maptoYstar quantities (C6) ====\n")
e <- extra[["C6"]]; Yd <- e$d$Y[e$dom]
ab <- range(Yd); Qb <- ab + 0.01 * c(-abs(ab[1]), abs(ab[2]))
cat(sprintf("range(Y)=[%.6f, %.6f]  Qbounds=[%.6f, %.6f]  #Q0o/Q1o outside Qbounds=%d  #outside [5e-4,.9995] after rescale=%d\n",
            ab[1], ab[2], Qb[1], Qb[2], sum(c(e$r$Q0o, e$r$Q1o) < Qb[1] | c(e$r$Q0o, e$r$Q1o) > Qb[2]),
            sum(((c(e$r$Q0o, e$r$Q1o) - ab[1]) / diff(ab)) < 5e-4 | ((c(e$r$Q0o, e$r$Q1o) - ab[1]) / diff(ab)) > 0.9995)))
cat("done.\n")
