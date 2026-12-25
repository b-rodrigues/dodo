# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 2: lavaan standardizedSolution() for the
# residual-covariance cells P4 and P5 (package section 11 step 6; derivation
# @sec-standardize-rescov: the standardized rescov row is the residual
# correlation theta_jk / sqrt(theta_jj theta_kk), with delta-method SEs).
#
# WHY A SEPARATE FILE. gen_rescov.R's SHA-256 is recorded in the preregistration (E-120)
# section 6 and that file ships byte-identical (a project export rule).
# This generator re-fits P4 and P5 with gen_rescov.R's call, unchanged, on
# the committed rescov_long.csv, and writes its own file and manifest (owner,
# 2026-11-24). gen_rescov.R, its outputs and MANIFEST_rescov.json are not
# touched.
#
# WHAT THIS CERTIFIES (docs/prereg-template.md 3a)
#   lavaan 0.7.2's standardizedSolution(type = "std.all") estimates and SEs
#   for P4 (unit variance) and P5 (marker metric) on rescov_long.csv: every
#   =~, ~~ and | row (thresholds, loadings, factor variances and covariance,
#   residual variances, the three residual covariances). Comparator differs
#   from dwlsmv in code, optimizer and Jacobian (lavaan's is numerical, below)
#   and SHARES the model definition and the standardization map g(theta).
# WHAT IT DOES NOT CERTIFY
#   The map itself (the derivation's chunk and test_translate_rescov.do 6a/6b
#   check it); SEs beyond lavaan's own; any other cell; multiple groups.
#
# TRAP -- THE SEs ARE NOT ANALYTIC (as 80_lavaan_standardized.R): lavaan's
# complex-step Jacobian of lav_standardize_all_x fails and it falls back to a
# forward difference, about 1.5e-8 relative against the analytic J_g on Case E
# (80_'s header). Spec 7.2's SE tier (1e-8 abs + 1e-5 rel) is far above that.
#
# LAVAAN CALL: gen_rescov.R's fit_cell(), copied verbatim:
#   sem(model, data, ordered = <all items>, estimator = "WLSMV",
#       parameterization = "delta", test = "scaled.shifted",
#       zero.add = c(0.5, 0), zero.keep.margins = TRUE, std.lv = <P4 TRUE, P5 FALSE>)
#   model "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f2 ~~ f1; y4 ~~ y1; y5 ~~ y2; y6 ~~ y3"
#
# STOP-THE-LINE CHECKS (tolerances set before the first run; none is a
# comparison tier):
#   [v] lavaan 0.7.2 (as gen_rescov.R)
#   [i] rescov_long.csv's md5 is the one MANIFEST_rescov.json records
#   [c] both fits converged
#   [r] every free parameterEstimates() row of P4 and P5 reproduces
#       lavaan_rescov_parameters.csv's est and se to 1e-10 relative: the same
#       fit as the committed tier-2 reference (same lavaan, data and call)
#   [g] each standardized rescov row equals theta_jk / sqrt(theta_jj theta_kk)
#       from the unstandardized estimates, 1e-12 (the derivation's identity)
#   [m] P4 and P5 agree on est_std to 1e-6 and on se to 1e-5 (80_'s
#       metric-invariance bounds, chosen there after measuring on Case E;
#       reused here unchanged, not re-tuned)
#   [n] no est_std or se is missing; the row set is the 30 rows expected
#
# FILES
#   fixtures/expected/lavaan_rescov_standardized.csv  long: cell, label, lhs,
#     op, rhs, est_std, se (labels paste0(lhs, op, rhs), as lavaan normalizes
#     them: a rescov is "y1~~y4"); se 0 on rows lavaan treats as fixed after
#     standardizing. Numbers sprintf("%.17g"). Read in Stata with
#     delimiters(",") stringcols(_all) and strtoreal().
#   fixtures/MANIFEST_rescov_std.json (own manifest; fixtures/verify.R entry)
#
# RUN (repository root):  Rscript fixtures/generate/gen_rescov_std.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

if (!requireNamespace("lavaan", quietly = TRUE))
  stop("lavaan is required for tier-2 fixtures.")
library(lavaan)
stopifnot(as.character(packageVersion("lavaan")) == "0.7.2")                       # [v]
LAVAAN_VER <- as.character(packageVersion("lavaan"))

OUT  <- file.path("fixtures", "expected")
MAN  <- file.path("fixtures", "MANIFEST_rescov_std.json")
DATF <- file.path("fixtures", "data", "rescov_long.csv")
PARF <- file.path(OUT, "lavaan_rescov_parameters.csv")

# [i] the committed data, by the md5 MANIFEST_rescov.json records
man0 <- jsonlite::fromJSON(file.path("fixtures", "MANIFEST_rescov.json"))
md5_want <- man0$files[["fixtures/data/rescov_long.csv"]]
md5_got  <- unname(tools::md5sum(DATF))
if (!identical(md5_got, md5_want))
  stop("rescov_long.csv md5 ", md5_got, " is not MANIFEST_rescov.json's ", md5_want)

dL <- read.csv(DATF)
dL[] <- lapply(dL, ordered)

f17 <- function(x) sprintf("%.17g", x)
fit_cell <- function(model, d, std.lv)          # gen_rescov.R, verbatim
  lavaan::sem(model, data = d, ordered = names(d), estimator = "WLSMV", parameterization = "delta",
              test = "scaled.shifted", zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = std.lv)

MODEL <- paste("f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6", "f2 ~~ f1",
               "y4 ~~ y1; y5 ~~ y2; y6 ~~ y3", sep = "; ")
CELLS <- list(P4 = TRUE, P5 = FALSE)
RESC  <- c("y1~~y4", "y2~~y5", "y3~~y6")

ref <- read.csv(PARF, colClasses = "character")
std <- list()
for (tag in names(CELLS)) {
  fit <- fit_cell(MODEL, dL, CELLS[[tag]])
  if (!isTRUE(lavInspect(fit, "converged"))) stop(tag, ": not converged")         # [c]

  # [r] the same fit as the committed reference
  pe <- lavaan::parameterEstimates(fit, ci = FALSE)
  pe$label <- paste0(pe$lhs, pe$op, pe$rhs)
  rr <- ref[ref$cell == tag & ref$free == "1", ]
  k  <- match(rr$label, pe$label)
  if (anyNA(k)) stop(tag, ": a committed free row is missing from the refit")
  gr <- max(abs(pe$est[k] / as.numeric(rr$est) - 1), abs(pe$se[k] / as.numeric(rr$se) - 1))
  cat(sprintf("%s refit vs lavaan_rescov_parameters.csv: max relative gap %.2e (est and se, %d free rows)\n",
              tag, gr, nrow(rr)))
  if (!(gr <= 1e-10)) stop(tag, ": the refit is not the committed fit")

  s <- standardizedSolution(fit, type = "std.all")
  s <- s[s$op %in% c("=~", "~~", "|"), ]
  s$label <- paste0(s$lhs, s$op, s$rhs)
  if (anyNA(s$est.std) || anyNA(s$se)) stop(tag, ": a missing est_std or se")       # [n]
  if (nrow(s) != 30 || !all(RESC %in% s$label)) stop(tag, ": not the 30 expected rows")

  # [g] the residual correlation, from the unstandardized estimates
  th <- function(a, b) pe$est[pe$label == paste0(a, "~~", b)]
  gg <- max(sapply(RESC, function(l) {
    p <- strsplit(l, "~~", fixed = TRUE)[[1]]
    abs(s$est.std[s$label == l] - th(p[1], p[2]) / sqrt(th(p[1], p[1]) * th(p[2], p[2])))
  }))
  cat(sprintf("%s standardized rescov vs theta_jk / sqrt(theta_jj theta_kk): max gap %.2e\n", tag, gg))
  if (!(gg <= 1e-12)) stop(tag, ": the standardized rescov is not the residual correlation")

  std[[tag]] <- data.frame(cell = tag, label = s$label, lhs = s$lhs, op = s$op, rhs = s$rhs,
                           est_std = s$est.std, se = s$se)
}

# [m] metric invariance
u <- std$P4; m <- std$P5
stopifnot(identical(u$label, m$label))
d_est <- max(abs(u$est_std - m$est_std)); d_se <- max(abs(u$se - m$se))
cat(sprintf("P4 vs P5 metric invariance: max|est_std gap| %.2e, max|se gap| %.2e\n", d_est, d_se))
stopifnot(d_est < 1e-6, d_se < 1e-5)

out <- do.call(rbind, std); rownames(out) <- NULL
out$est_std <- f17(out$est_std); out$se <- f17(out$se)
f <- file.path(OUT, "lavaan_rescov_standardized.csv")
write_csv_lf(out, f)

write_manifest(MAN, f,
  seeds = "none (deterministic given rescov_long.csv)",
  extra = list(packages = c(
    paste("lavaan", LAVAAN_VER, "(asserted == 0.7.2 at run time)"),
    "generator: fixtures/generate/gen_rescov_std.R (gen_rescov.R is hashed in prereg-p9.md and unchanged)",
    paste("se type:", lavInspect(fit, "options")$se),
    "standardizedSolution(type = 'std.all'), rows =~ ~~ |; se by lavaan's forward-difference Jacobian (complex step fails), ~1.5e-8 relative vs analytic on Case E",
    "lavaan call: gen_rescov.R fit_cell() verbatim; P4 std.lv TRUE, P5 std.lv FALSE",
    paste0("data md5 (committed input): rescov_long.csv ", md5_got),
    "stop-the-line: refit reproduces lavaan_rescov_parameters.csv 1e-10 rel; rescov rows = theta_jk/sqrt(theta_jj theta_kk) 1e-12; P4 vs P5 est_std 1e-6, se 1e-5",
    R.version.string)))

cat(sprintf("%s written (%d rows); %s written.\n", f, nrow(out), MAN))
