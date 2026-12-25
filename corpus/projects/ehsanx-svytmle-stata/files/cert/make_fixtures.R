# =====================================================================
# make_fixtures.R -- R-side reference results for the Stata certification.
#
# For each case: build a survey design, reproduce the EXACT cross-fitting folds
# the R package draws (set.seed(s); make_cf_folds(...) consumes the same RNG
# stream as set.seed(s); svytmle(..., arms = "cf"), because nothing before the
# engine's fold draw uses random numbers), fit svytmle() with learners = "SL.glm"
# (a single-learner SuperLearner returns the plain glm predictions), and write
#   fixtures/<case>.dta     the data + `fold` (NA outside the domain) + R's
#                           per-row g / eif1 / eif0 for deep diagnostics
#   fixtures/expected.csv   case, key, value  (R's results)
#   fixtures/manifest.csv   how the Stata side must svyset and call svytmle
# The Stata side (run_cert.do) calls svytmle with foldvar(fold) and compares.
#
# Run:  Rscript cert/make_fixtures.R [repo-path] [nhanes-dir]
#       from the repository root (repo-path defaults to "."). Needs the certified
#       R stack: R 4.5.1, svytmle 0.1.2 (remotes::install_github(
#       "ehsanx/svytmle@5534234")), tmle 2.1.1, survey 4.4-8, SuperLearner 2.0-29,
#       haven. Other versions may move the reference values.
#       The NHANES cases need E1_imputed.rds ... E4_imputed.rds, built by the
#       public pipeline https://github.com/ehsanx/Survey-TMLE-codes (nhanes/
#       00_download_cache.R, 01_build_analytic.R, 02_impute.R). Give their folder
#       as nhanes-dir or in the environment variable SVYTMLE_NHANES_DIR; without
#       it the NHANES cases are skipped and their earlier rows in expected.csv and
#       manifest.csv are kept. Frames rebuilt from a fresh NHANES download can
#       differ slightly if NCHS has revised the source files.
# =====================================================================
suppressPackageStartupMessages({
  library(svytmle); library(survey); library(haven)
})

args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) >= 1) args[1] else "."
if (!file.exists(file.path(repo, "svytmle.ado")))
  stop("svytmle.ado not found in '", repo, "': run from the repository root ",
       "or pass the repository path as the first argument")
out  <- file.path(repo, "cert", "fixtures")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
nh_dir <- if (length(args) >= 2) args[2] else Sys.getenv("SVYTMLE_NHANES_DIR", "")

# the certified reference stack; other versions may move the reference values
cert_stack <- c(svytmle = "0.1.2", tmle = "2.1.1", survey = "4.4.8", SuperLearner = "2.0.29")
found <- vapply(names(cert_stack), function(p) as.character(packageVersion(p)), "")
off <- found != cert_stack
stack_note <- c(if (any(off)) paste0(names(cert_stack)[off], " ", found[off],
                                      " (certified ", cert_stack[off], ")"),
                if (getRversion() != "4.5.1") paste0("R ", getRversion(), " (certified 4.5.1)"))
stack_note <- paste(stack_note, collapse = "; ")
if (nzchar(stack_note)) {
  msg <- paste0("not the certified R stack: ", stack_note)
  if (Sys.getenv("SVYTMLE_ALLOW_STACK") != "1")
    stop(msg, ". Set SVYTMLE_ALLOW_STACK=1 to rebuild anyway.")
  message("NOTE: ", msg)
}
skipped <- character(0)   # NHANES cases whose input frames are missing in this run

expected <- list(); manifest <- list()

# exact fold balance: every stratum's domain PSUs split evenly over the folds
fold_balance <- function(strata, psu, fold) {
  key <- unique(data.frame(s = strata, p = psu, f = fold))
  tab <- table(factor(key$s), factor(key$f, levels = sort(unique(fold))))
  uneven <- sum(apply(tab, 1, function(r) max(r) != min(r)))
  c(fold_exact = as.numeric(uneven == 0), n_uneven = uneven)
}

# capture the folds make_cf_folds() returns inside a call (svyaipw draws them
# AFTER its single-fit SuperLearner calls, so they differ from svytmle's)
capture_folds <- function(expr) {
  env <- new.env()
  assign(".cap_env", env, envir = globalenv())
  suppressMessages(trace(svytmle:::make_cf_folds, print = FALSE,
                         exit = quote(assign("fold", returnValue(),
                                             envir = get(".cap_env", envir = globalenv()))),
                         where = asNamespace("svytmle")))
  on.exit(suppressMessages(untrace(svytmle:::make_cf_folds, where = asNamespace("svytmle"))))
  val <- eval.parent(substitute(expr))
  list(value = val, fold = as.integer(get("fold", envir = env)))
}

# hand-built AIPW-CF (svytmle:::aipw_arms, cf arm) with given folds, exposing the
# per-arm pseudo-outcomes for PO means / RR / OR; anchored to svyaipw's ATE + SE
aipw_reference <- function(prep, fold, g_bound, nuisance_weights) {
  obs <- prep$obs; inpop <- prep$inpop
  sub <- if (is.null(inpop)) seq_len(nrow(obs)) else which(inpop)
  d <- obs[sub, , drop = FALSE]; n <- nrow(d); w <- d$weight
  W <- d[, prep$wnames, drop = FALSE]; XA <- d[, c("A", prep$wnames), drop = FALSE]
  Xa1 <- data.frame(A = 1, W); Xa0 <- data.frame(A = 0, W)
  Q1 <- Q0 <- g <- numeric(n)
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    wt <- if (identical(nuisance_weights, "survey"))
      svytmle:::.cf_train_weights(w, d$strata, d$cluster, fold, v) else NULL
    qf <- svytmle:::.sl(d$Y[tr], XA[tr, ], weights = wt, "SL.glm")
    gf <- svytmle:::.sl(d$A[tr], W[tr, ], weights = wt, "SL.glm")
    Q1[ho] <- qf(Xa1[ho, ]); Q0[ho] <- qf(Xa0[ho, ]); g[ho] <- gf(W[ho, ])
  }
  cl <- function(x, lo, hi) pmin(pmax(x, lo), hi)
  g <- cl(g, g_bound, 1 - g_bound); Q1 <- cl(Q1, 1e-3, 1 - 1e-3); Q0 <- cl(Q0, 1e-3, 1 - 1e-3)
  D  <- d$A * (d$Y - Q1) / g - (1 - d$A) * (d$Y - Q0) / (1 - g) + Q1 - Q0
  D1 <- d$A * (d$Y - Q1) / g + Q1
  D0 <- (1 - d$A) * (d$Y - Q0) / (1 - g) + Q0
  psi <- sum(w * D) / sum(w); psi1 <- sum(w * D1) / sum(w); psi0 <- sum(w * D0) / sum(w)
  se <- if (is.null(inpop))
    svytmle:::.se_des(D - psi, d$strata, d$cluster, w, clustered = TRUE)$se
  else svytmle:::.se_des(D - psi, obs$strata, obs$cluster, obs$weight, clustered = TRUE,
                          nest = TRUE, inpop = inpop)$se
  ro <- svytmle::delta_rr_or(psi1, psi0, D1 - psi1, D0 - psi0,
                             strata = obs$strata, cluster = obs$cluster, weight = obs$weight,
                             nest = TRUE, inpop = inpop)
  list(psi = psi, se = se, psi1 = psi1, psi0 = psi0, g = g, D = D - psi,
       rr = ro[ro$estimand == "RR", ], or = ro[ro$estimand == "OR", ])
}

# --------------------------------------------------------------------------
run_case <- function(id, data, psu, strata, weight, outcome, treatment,
                     covariates, inpop = NULL, seed = 1L, V = 5L,
                     nuisance_weights = "unweighted", g_bound = 0.05,
                     note = "") {
  # psu = "_n": observation-level design (Stata: svyset _n); strata = NULL:
  # unstratified (R: one constant stratum, identical to no strata)
  st_psu <- psu; st_str <- if (is.null(strata)) "" else strata
  if (identical(psu, "_n")) { data$.rowid <- seq_len(nrow(data)); psu <- ".rowid" }
  if (is.null(strata)) { data$.str1 <- 1L; strata <- ".str1" }
  f_ids <- as.formula(paste0("~", psu))
  f_str <- as.formula(paste0("~", strata))
  f_w   <- as.formula(paste0("~", weight))
  # literal formulas inlined in the call, so svytmle recovers the raw columns
  des <- eval(bquote(svydesign(ids = .(f_ids), strata = .(f_str),
                               weights = .(f_w), data = data, nest = TRUE)))
  rows <- if (is.null(inpop)) seq_len(nrow(data)) else which(data[[inpop]])
  set.seed(seed)
  fold <- as.integer(svytmle:::make_cf_folds(data[[strata]][rows], data[[psu]][rows], V))
  sub <- if (is.null(inpop)) NULL else as.formula(paste0("~", inpop))
  set.seed(seed)
  fit <- svytmle(des, outcome, treatment, covariates, learners = "SL.glm",
                 subset = sub, arms = "cf", cf_folds = V, g_bound = g_bound,
                 nuisance_weights = nuisance_weights)
  r   <- fit$results[fit$results$method == "Fully-Aware-CF", ]
  cmp <- fit$arm_components[["Fully-Aware-CF"]]
  rr  <- riskratio(fit); or <- oddsratio(fit)
  d   <- fit$diagnostics
  vals <- c(b = r$b, se = r$se, df = r$df, lcl = r$lcl, ucl = r$ucl,
            psi1 = cmp$psi1, psi0 = cmp$psi0,
            rr = rr$est, se_logrr = rr$se_log, rr_lo = rr$lo, rr_hi = rr$hi,
            or = or$est, se_logor = or$se_log, or_lo = or$lo, or_hi = or$hi,
            eps_max = d$eps_cf, g_min = d$g_cf_min, g_max = d$g_cf_max,
            V_eff = d$cf_V_eff, n = fit$n, n_domain = fit$n_domain,
            n_psu = fit$n_psu, n_strata = fit$n_strata,
            fold_balance(data[[strata]][rows], data[[psu]][rows], fold))

  # ---- AIPW-CF: svyaipw with its own folds (captured), + hand-built reference
  set.seed(seed)
  cap <- capture_folds(svyaipw(des, outcome, treatment, covariates, learners = "SL.glm",
                               subset = sub, arms = "cf", cf_folds = V, g_bound = g_bound,
                               nuisance_weights = nuisance_weights))
  ai <- cap$value$results
  prep <- svytmle:::.prepare_engine_input(des, outcome, treatment, covariates,
                                          subset = sub, family = "binomial")
  ref <- aipw_reference(prep, cap$fold, g_bound, nuisance_weights)
  if (abs(ref$psi - ai$b) > 1e-12 || abs(ref$se - ai$se) > 1e-12)
    stop(id, ": hand-built AIPW reference does not reproduce svyaipw (",
         ref$psi - ai$b, ", ", ref$se - ai$se, ")")
  fb_a <- fold_balance(data[[strata]][rows], data[[psu]][rows], cap$fold)
  avals <- c(aipw_b = ai$b, aipw_se = ai$se, aipw_df = ai$df, aipw_lcl = ai$lcl,
             aipw_ucl = ai$ucl, aipw_psi1 = ref$psi1, aipw_psi0 = ref$psi0,
             aipw_rr = ref$rr$est, aipw_se_logrr = ref$rr$se_log,
             aipw_or = ref$or$est, aipw_se_logor = ref$or$se_log,
             aipw_g_min = min(ref$g), aipw_g_max = max(ref$g),
             aipw_V_eff = length(unique(cap$fold)),
             aipw_fold_exact = unname(fb_a["fold_exact"]),
             aipw_n_uneven = unname(fb_a["n_uneven"]))
  vals <- c(vals, avals)
  expected[[id]] <<- data.frame(case = id, key = names(vals), value = unname(vals))

  # ---- export the data (factors -> labelled integers 1..k, base = level 1)
  keep <- unique(c(if (st_psu != "_n") psu, if (st_str != "") strata,
                   weight, outcome, treatment, covariates, inpop))
  ex <- data[, keep, drop = FALSE]
  if (!is.null(inpop)) ex[[inpop]] <- as.integer(ex[[inpop]])
  ex$fold <- NA_integer_;  ex$fold[rows]  <- fold
  ex$r_g  <- NA_real_;     ex$r_g[rows]   <- fit$g_cf
  ex$r_eif1 <- NA_real_;   ex$r_eif1[rows] <- cmp$eif1
  ex$r_eif0 <- NA_real_;   ex$r_eif0[rows] <- cmp$eif0
  ex$fold_aipw <- NA_integer_; ex$fold_aipw[rows] <- cap$fold
  ex$r_ag   <- NA_real_;   ex$r_ag[rows]   <- ref$g
  ex$r_aeif <- NA_real_;   ex$r_aeif[rows] <- ref$D
  for (nm in names(ex)) if (is.logical(ex[[nm]])) ex[[nm]] <- as.integer(ex[[nm]])
  write_dta(ex, file.path(out, paste0(id, ".dta")), version = 14)

  is_fac <- vapply(data[, covariates, drop = FALSE], is.factor, logical(1))
  cov_st <- paste(ifelse(is_fac, paste0("i.", covariates), covariates), collapse = " ")
  manifest[[id]] <<- data.frame(
    case = id, file = paste0(id, ".dta"), psu = st_psu, strata = st_str,
    weight = weight, outcome = outcome, treatment = treatment,
    covariates = cov_st, subpop = if (is.null(inpop)) "" else inpop,
    nuisance = nuisance_weights, gbound = g_bound, folds = V, note = note)
  cat(sprintf("%-14s b = %.8f  se = %.8f  df = %d  V_eff = %d  n_dom = %d\n",
              id, r$b, r$se, as.integer(r$df), as.integer(d$cf_V_eff), fit$n_domain))
  invisible(fit)
}

# ---------------------------------------------------------- synthetic cases
# C1: the package's simulation DGP, whole sample, globally unique PSU ids
pop <- make_population("standard", "simple", truth_M = 1e4L)
c1  <- draw_sample(pop, sample_seed = 7L)
run_case("C1_sim", c1, "cluster", "strata", "weight", "Y", "A",
         c("L1", "L2", "L3", "L4"), seed = 11L,
         note = "simulation DGP, whole sample")

# NHANES-like: PSU ids 1..3 REPEAT across 15 strata; a 4-level factor; a domain
# that leaves one PSU with ZERO in-domain rows (exercises the df rule)
mk_nested <- function(seed, n_str = 15L, n_psu = 3L, m = 40L) {
  set.seed(seed)
  d <- expand.grid(i = seq_len(m), psu = seq_len(n_psu), stratum = seq_len(n_str))
  d$i <- NULL
  n <- nrow(d)
  u <- rnorm(n_str * n_psu, sd = 0.4)[(d$stratum - 1) * n_psu + d$psu]
  d$age  <- round(runif(n, 18, 80))
  d$sex  <- factor(sample(c("Male", "Female"), n, TRUE), levels = c("Male", "Female"))
  d$race <- factor(sample(c("W", "B", "H", "O"), n, TRUE, prob = c(.5, .2, .2, .1)),
                   levels = c("W", "B", "H", "O"))
  d$inc  <- round(runif(n, 0, 5), 2)
  lp_a <- -0.5 + 0.02 * (d$age - 50) + 0.4 * (d$sex == "Female") - 0.2 * d$inc +
          0.3 * (d$race == "B") + u
  d$A <- rbinom(n, 1, plogis(lp_a))
  lp_y <- -1 + 0.5 * d$A + 0.03 * (d$age - 50) + 0.3 * (d$race == "H") - 0.15 * d$inc + u
  d$Y <- rbinom(n, 1, plogis(lp_y))
  d$wt <- round(exp(rnorm(n, 7, 0.6)) * (1 + 0.5 * (d$race != "W")), 1)
  d$dom <- d$age >= 25 & !(d$stratum == 1 & d$psu == 3)
  d
}
c2 <- mk_nested(2026L)
run_case("C2_nested_dom", c2, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "race", "inc"), inpop = "dom", seed = 22L,
         note = "nested PSU ids, factor covariates, domain with an empty PSU")
run_case("C3_nested_svy", c2, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "race", "inc"), inpop = "dom", seed = 33L,
         nuisance_weights = "survey", note = "C2 with nuisance_weights = survey")
c2w <- c2; c2w$dom <- NULL
run_case("C3b_nested_whole", c2w, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "race", "inc"), seed = 34L,
         note = "nested PSU ids, whole sample (routed through the domain path in R)")

# C4: small n -> tmle's lower bound 5/sqrt(n)/log(n) > 0.05 binds
c4 <- mk_nested(404L, n_str = 8L, n_psu = 2L, m = 5L)
c4$dom <- NULL
run_case("C4_small_n", c4, "psu", "stratum", "wt", "Y", "A", c("age", "inc"),
         seed = 44L, note = "n = 80, tmle g lower bound binds")

# C5: 2 PSUs per stratum (V_eff = 2), high-CV weights
c5 <- mk_nested(505L, n_str = 30L, n_psu = 2L, m = 20L)
c5$wt <- round(c5$wt * exp(rnorm(nrow(c5), 0, 1)), 1)
c5$dom <- NULL
run_case("C5_two_psu", c5, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "race", "inc"), seed = 55L, V = 5L,
         note = "2 PSUs/stratum, leave-one-PSU-per-stratum-out, high-CV weights")

# --------------------------------- hard cases: edge designs and numerical stress (C6-C13)
# C6: unstratified cluster design (svyset psu [pw=]) with survey-weighted nuisances
c6 <- mk_nested(606L, n_str = 1L, n_psu = 24L, m = 30L)
c6$dom <- NULL
run_case("C6_unstrat_svy", c6, "psu", NULL, "wt", "Y", "A",
         c("age", "sex", "race", "inc"), seed = 66L, nuisance_weights = "survey",
         note = "unstratified design, nuisance_weights = survey")
# C7: observation-level design (svyset _n [pw=]), unstratified, survey nuisances
c7 <- mk_nested(707L, n_str = 1L, n_psu = 1L, m = 600L)
c7$dom <- NULL; c7$psu <- NULL; c7$stratum <- NULL
run_case("C7_obs_level", c7, "_n", NULL, "wt", "Y", "A",
         c("age", "sex", "race", "inc"), seed = 77L, nuisance_weights = "survey",
         note = "observation-level design (svyset _n), survey nuisances")
# C8: domain inside the lowest stratum, survey nuisances
c8 <- mk_nested(808L, n_str = 6L, n_psu = 4L, m = 40L)
c8$dom <- c8$stratum == 1
run_case("C8_dom_stratum1", c8, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "inc"), inpop = "dom", seed = 88L,
         nuisance_weights = "survey", note = "domain inside stratum 1, survey nuisances")
# C9: the base level of a factor lives in ONE PSU, so the training fold that
# excludes it is rank deficient (R's glm aliases the LAST collinear dummy)
c9 <- mk_nested(909L, n_str = 10L, n_psu = 2L, m = 40L)
c9$dom <- NULL
lv <- c("W", "B", "H", "O")
r9 <- sample(c("B", "H", "O"), nrow(c9), TRUE)
r9[c9$stratum == 1 & c9$psu == 1] <- "W"
c9$race <- factor(r9, levels = lv)
run_case("C9_base_one_psu", c9, "psu", "stratum", "wt", "Y", "A",
         c("age", "race", "inc"), seed = 99L,
         note = "factor base level confined to one PSU (rank-deficient training fold)")
# C10: a covariate with a huge offset relative to its spread (mean/sd ~ 1e6)
c10 <- mk_nested(1010L, n_str = 12L, n_psu = 3L, m = 30L)
c10$dom <- NULL
c10$yr <- 2e6 + round(rnorm(nrow(c10)), 3)
c10$Y <- rbinom(nrow(c10), 1, plogis(-0.8 + 0.5 * c10$A + 0.4 * (c10$yr - 2e6)))
run_case("C10_offset_cov", c10, "psu", "stratum", "wt", "Y", "A",
         c("age", "inc", "yr"), seed = 110L, note = "covariate with mean/sd ~ 1e6")
# C11: zero weights inside the domain (rows and one whole PSU), survey nuisances
c11 <- mk_nested(1111L, n_str = 10L, n_psu = 3L, m = 30L)
c11$wt[sample(nrow(c11), 40)] <- 0
c11$wt[c11$stratum == 4 & c11$psu == 2] <- 0
run_case("C11_zero_wt", c11, "psu", "stratum", "wt", "Y", "A",
         c("age", "sex", "race", "inc"), inpop = "dom", seed = 111L,
         nuisance_weights = "survey", note = "zero weights in the domain incl. a whole PSU")

# C12/C13: complete separation (R's glm.fit hits maxit / fitted 0-1 warnings);
# the IRLS must follow glm.fit's QR trajectory, not a normal-equations solve
c12 <- mk_nested(1212L, n_str = 6L, n_psu = 2L, m = 20L)
c12$dom <- NULL
c12$Y <- as.integer(c12$inc > 2.5)                     # Y determined by inc
run_case("C12_sep_Q", c12, "psu", "stratum", "wt", "Y", "A", c("age", "inc"),
         seed = 121L, note = "complete separation in the outcome model")
c13 <- mk_nested(1313L, n_str = 6L, n_psu = 2L, m = 20L)
c13$dom <- NULL
c13$A <- as.integer(c13$age + 10 * c13$inc > 75)       # A determined by covariates
run_case("C13_sep_g", c13, "psu", "stratum", "wt", "Y", "A", c("age", "inc"),
         seed = 131L, nuisance_weights = "survey",
         note = "complete separation in the propensity model, survey nuisances")

# ------------------------------------------------------------ NHANES cases
if (!nzchar(nh_dir)) message("no NHANES folder given: NHANES cases skipped")
for (e in paste0("E", 1:4)) {
  id <- paste0("N", substring(e, 2), "_nhanes_", e)
  f <- file.path(nh_dir, paste0(e, "_imputed.rds"))
  if (!nzchar(nh_dir) || !file.exists(f)) {
    if (nzchar(nh_dir)) message("skipping ", e, " (", f, " not found)")
    skipped <- c(skipped, id, if (e == "E1") "N1s_nhanes_E1_svy")
    next
  }
  obs <- readRDS(f)
  covs <- attr(obs, "covs")
  obs <- as.data.frame(obs)
  run_case(paste0("N", substring(e, 2), "_nhanes_", e), obs, "SDMVPSU", "SDMVSTRA",
           "WTMEC_POOLED", "Y", "A", covs, inpop = "inpop", seed = 20260607L,
           note = paste("NHANES example", e, "(single imputation), domain inpop"))
}
f <- file.path(nh_dir, "E1_imputed.rds")
if (nzchar(nh_dir) && file.exists(f)) {
  obs <- readRDS(f); covs <- attr(obs, "covs"); obs <- as.data.frame(obs)
  run_case("N1s_nhanes_E1_svy", obs, "SDMVPSU", "SDMVSTRA", "WTMEC_POOLED", "Y", "A",
           covs, inpop = "inpop", seed = 7L, nuisance_weights = "survey",
           note = "NHANES E1 with nuisance_weights = survey")
}

new_exp <- do.call(rbind, expected)
new_man <- do.call(rbind, manifest)
# keep earlier results for cases not rebuilt in this run (e.g. NHANES without the frames)
old_exp_f <- file.path(out, "expected.csv"); old_man_f <- file.path(out, "manifest.csv")
if (file.exists(old_exp_f) && file.exists(old_man_f)) {
  old_exp <- read.csv(old_exp_f, stringsAsFactors = FALSE)
  old_man <- read.csv(old_man_f, stringsAsFactors = FALSE)
  cand <- setdiff(old_man$case, new_man$case)
  keep <- intersect(cand, skipped)
  drop <- setdiff(cand, keep)
  if (length(drop))
    message("dropping earlier rows of cases no longer built: ", paste(drop, collapse = ", "))
  if (length(keep)) {
    message("keeping earlier results for cases not rebuilt here: ", paste(keep, collapse = ", "))
    new_exp <- rbind(new_exp, old_exp[old_exp$case %in% keep, names(new_exp)])
    new_man <- rbind(new_man, old_man[old_man$case %in% keep, names(new_man)])
  }
}
write.csv(new_exp, file.path(out, "expected.csv"), row.names = FALSE)
write.csv(new_man, file.path(out, "manifest.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
cat("wrote", length(expected), "cases to", out, "\n")
if (nzchar(stack_note)) message("NOTE: built with a non-certified R stack: ", stack_note)
