# =====================================================================
# edge_probes.R -- what svytmle (arms = "cf", SL.glm) ACTUALLY does on the
# edge cases listed in SPEC.md section E, and whether ref_cf.R follows it.
#   Rscript dev/edge_probes.R      (needs R svytmle 0.1.2; see dev/SPEC.md)
# =====================================================================
suppressPackageStartupMessages({ library(svytmle); library(survey) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "ref_cf.R"))

base <- function(seed = 1L, H = 6L, J = 3L, n0 = 30L) {
  set.seed(seed)
  stratum <- rep(seq_len(H), each = J * n0); cluster <- rep(seq_len(H * J), each = n0)
  N <- length(stratum); x1 <- rnorm(N); x2 <- rnorm(N)
  A <- rbinom(N, 1, plogis(0.4 * x1)); Y <- rbinom(N, 1, plogis(-0.5 + 0.7 * A + 0.5 * x1))
  data.frame(stratum, cluster, weight = runif(N, 10, 50), x1, x2, A, Y)
}
try_fit <- function(d, seed = 1L, ...) {
  des <- svydesign(ids = ~cluster, strata = ~stratum, weights = ~weight, data = d)
  set.seed(seed)
  w <- character(0)
  out <- tryCatch(withCallingHandlers(
    svytmle(des, "Y", "A", c("x1", "x2"), learners = "SL.glm", ...),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  list(out = out, warn = unique(w))
}
show <- function(lab, r) {
  cat("\n---", lab, "---\n")
  if (is.character(r$out)) cat(r$out, "\n") else print(r$out$results[, c("b", "se", "df", "lcl", "ucl")])
  if (length(r$warn)) cat("  warnings:", paste(substr(r$warn, 1, 90), collapse = " | "), "\n")
}
ref_on <- function(d, seed = 1L, V = 5L, ...) {
  set.seed(seed); f <- as.integer(svytmle:::make_cf_folds(d$stratum, d$cluster, V))
  X <- as.matrix(d[, c("x1", "x2")])
  suppressWarnings(ref_cf(d$Y, d$A, X, d$stratum, d$cluster, d$weight, fold = f, ...))
}

d <- base(); d$Y <- 0L
show("E1 Y constant (all 0) on the domain", try_fit(d))
d <- base(); d$A <- 0L
show("E2a A constant = 0 on the domain", try_fit(d))
d <- base(); d$A <- 1L
show("E2b A constant = 1 on the domain", try_fit(d))

# E3: Y = 1 only inside stratum-1 PSUs -> training folds without them have Y all 0
d <- base(seed = 3L); d$Y[d$stratum != 1L] <- 0L
r <- try_fit(d, seed = 2L); show("E3 Y all-0 in some training folds (SuperLearner NNLS coef = 0 -> pred 0)", r)
if (!is.character(r$out)) {
  rr <- ref_on(d, seed = 2L)
  cat(sprintf("  ref vs svytmle: |db| = %.2e  |dse| = %.2e  |dg| = %.2e\n",
              abs(rr$b - r$out$results$b), abs(rr$se - r$out$results$se), max(abs(rr$g1o - r$out$g_cf))))
}

# E4: separation in the TARGETING step: every treated unit has Y = 1
d <- base(seed = 4L); d$Y[d$A == 1L] <- 1L
r <- try_fit(d, seed = 3L); show("E4 Y = 1 for every A = 1 row (fluctuation separation)", r)
if (!is.character(r$out)) {
  rr <- ref_on(d, seed = 3L); rn <- ref_on(d, seed = 3L, targeting = "newton")
  cat(sprintf("  ref(irls) vs svytmle: |db| = %.2e |dse| = %.2e ; eps_irls = (%.6g, %.6g) eps_newton = (%.6g, %.6g) ; ref(newton) |db| = %.2e\n",
              abs(rr$b - r$out$results$b), abs(rr$se - r$out$results$se),
              rr$eps_irls[1], rr$eps_irls[2], rr$eps_newton[1], rr$eps_newton[2],
              abs(rn$b - r$out$results$b)))
}

# E5: missing values
d <- base(); d$x1[5] <- NA
show("E5a NA in a covariate on the domain", try_fit(d))
d <- base(); d$Y[5] <- NA
show("E5b NA in the outcome on the domain", try_fit(d))
d <- base(); d$x1[d$x2 > 1.5] <- NA; d$dom <- !(d$x2 > 1.5)
show("E5c NA in a covariate OUTSIDE the domain (allowed)", try_fit(d, subset = ~dom))

# E6: a stratum with a single PSU on the FULL design
d <- base(); d$cluster[d$stratum == 2L] <- min(d$cluster[d$stratum == 2L])
show("E6 single-PSU stratum on the full design", try_fit(d))

# E7: subset that is all TRUE -> whole-sample path (identical numbers)
d <- base(); d$all <- TRUE
a <- try_fit(d, seed = 9L); b <- try_fit(d, seed = 9L, subset = ~all)
cat(sprintf("\n--- E7 subset all-TRUE == no subset: |db| = %.1e |dse| = %.1e ---\n",
            abs(a$out$results$b - b$out$results$b), abs(a$out$results$se - b$out$results$se)))
cat("done.\n")
