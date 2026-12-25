# ---------------------------------------------------------------------------
# Drafted 2026-11-27; first executed 2026-12-01 under R 4.6.0, lavaan 0.7.2 (refit gap 0,
# every stop-the-line check passed, 508 rows). Under R 4.5.2 the [r] refit stop failed at
# 1.96e-7 (milestone laptop); not loosened.
#
# dwlsmv fixture generation -- tier 2: lavaan 0.7.2 scaled fit indices, SRMR and
# residual correlations for the residual-covariance cells P4 and P5 (package section 11,
# coverage gap B4 of the step 6 review; package section 9 and owner decision D6).
#
# WHY A SEPARATE FILE. gen_rescov.R SHA-256 is recorded in prereg-p9.md section 6 and
# it ships byte-identical. As gen_rescov_std.R, this generator re-fits P4 and P5 with
# the fit_cell() of gen_rescov.R unchanged on the committed rescov_long.csv and writes its own
# file and manifest. gen_rescov.R, its outputs and MANIFEST_rescov.json are not touched.
#
# WHAT THIS CERTIFIES (docs/prereg-template.md 3a)
#   lavaan 0.7.2: chisq.scaled, df, baseline.chisq(.scaled), baseline.df, rmsea.scaled,
#   cfi.scaled, tli.scaled, ntotal (the measure set of 99f_lavaan_fitindices.R), the
#   srmr family, and the pair table (r, rho, e, gamma_kk, z) of 99t_lavaan_srmr.R, for P4
#   (unit variance) and P5 (marker) on rescov_long.csv, where three pairs (y1~~y4, y2~~y5,
#   y3~~y6) are freed. The comparator differs from dwlsmv in code and optimizer and SHARES
#   the model definition and the formulas (the formulas are checked in the derivation).
# WHAT IT DOES NOT CERTIFY
#   Any other cell; multiple groups; the ranking rule (lavaan has none); that the
#   first-order condition e_jk = 0 holds exactly (it holds to the convergence of each
#   optimizer); a pair repaired or at the bound (none occurs in these data).
#
# OWNER DECISION D6 (package section 9): freed pairs stay in e(Resid), e(Nresid) and the
# ranking at their computed near-zero values, SRMR keeps divisor P + p. The lavaan
# convention for freed pairs is a validation item, not a reason to alter the definition.
# So the SRMR convention is RECORDED here, not asserted: besides the lavaan srmr the file
# carries the hand value with the dwlsmv definition (all pairs, divisor P + p) and two
# alternatives (freed pairs left out, divisor P + p, and P + p - k); the run prints which
# one the lavaan srmr equals.
#
# THE THIRD CELL, P4one (chosen after measuring; not one of the P4, P5 of gen_rescov.R).
# P4 and P5 fit these data with T3 = 2.71 on df = 5 (measured 2026-11-27 in a scratch
# run): RMSEA is 0 and CFI is 1 at their clamps, so those two indices cannot see an error
# in the df, in T3 or in the baseline, and only TLI is informative. P4one is the P4 model
# with ONE residual covariance (y4 ~~ y1) on the same data, std.lv TRUE, df = 7: T3 = 45.9,
# RMSEA 0.075, CFI 0.976, TLI 0.949, SRMR 0.041 (same scratch run), every index away from
# a clamp, and two non-freed pairs (y2~~y5, y3~~y6) with genuine residuals beside the
# freed one. It is a new model, fitted only here; gen_rescov.R and its cells are untouched.
# Delete the P4one lines (MODEL1 and the CELLS entry) to return to the two cells of the brief.
#
# LAVAAN CALL: fit_cell() of gen_rescov.R, verbatim (as gen_rescov_std.R):
#   sem(model, data, ordered = all items, estimator = "WLSMV", parameterization = "delta",
#       test = "scaled.shifted", zero.add = c(0.5, 0), zero.keep.margins = TRUE,
#       std.lv = TRUE for P4, FALSE for P5)
#   model "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f2 ~~ f1; y4 ~~ y1; y5 ~~ y2; y6 ~~ y3"
#
# STOP-THE-LINE CHECKS (set before the first run; none is a comparison tier):
#   [v] lavaan 0.7.2
#   [i] rescov_long.csv md5 is the one MANIFEST_rescov.json records
#   [c] both fits converged
#   [r] every free parameterEstimates() row reproduces lavaan_rescov_parameters.csv, est and
#       se, to 1e-10 relative (the same fit as the committed tier-2 reference)
#   [f] the fit-measure set is finite; df = 5 (15 pairs - 10 free; P4one: 7), baseline.df = 15,
#       ntotal = 1000
#   [1] raw e equals residuals(type = "raw")$cov to 1e-12; srmr_bentler^2 (T + P + p) =
#       srmr^2 (P + p) to 1e-10 (thresholds drop out, as in 99t_ [1]); max threshold
#       residual <= 1e-5. NOT a stop: srmr against the hand value (that is the D6
#       convention, recorded)
#   [2] the pair set is the 15 pairs of y1..y6; the freed pairs are exactly y1~~y4, y2~~y5,
#       y3~~y6; no pair has an empty cell (none repaired); no |r| >= 0.999
#   [3] the freed residuals of lavaan satisfy |e_jk| <= (1e-5 + 1e-4 |rho_jk|) + (1e-8 + 1e-8 |r_jk|),
#       the e tolerance of 99t_ (theta-hat tier + correlation tier): if the comparator
#       misses the first-order condition at the tier of the test itself, the comparison is
#       not meaningful (a plausibility floor built from existing tiers, not a new tolerance)
#   DIAGNOSTICS, PRINTED, NOT ASSERTED: P4 against P5 on every fit measure (lavaan against
#   lavaan; the metric changes nothing); T3 against df (a fit at a clamp of RMSEA, CFI, TLI
#   is a weaker test of the Stata index code).
#
# FILES
#   fixtures/expected/lavaan_rescov_fitidx.csv  long: cell, quantity, i, j, item_i, item_j,
#     value (i, j, item_i, item_j empty for scalar quantities; values sprintf("%.17g")).
#     Scalars: the nine fit measures under the lavaan names; npar; N; p; P; n_freed;
#       srmr, srmr_bentler_nomean, srmr_bentler, crmr_nomean (lavaan own);
#       srmr_hand (all pairs, divisor P + p: the dwlsmv definition), crmr_hand (divisor P);
#       srmr_hand_nofreed_Pp, srmr_hand_nofreed_PpK (freed pairs left out; divisor P + p,
#       P + p - n_freed); srmr_conv_gap = |srmr - srmr_hand|; n_thresholds; max_th_resid;
#       max_abs_e_freed, min_abs_e_nonfreed, max_abs_z_freed, min_abs_z_nonfreed,
#       freed_last (1 if max_abs_z_freed < min_abs_z_nonfreed);
#       srmr_tol, crmr_tol (sqrt(sum e_tol^2 / (P + p)), and / P: the bound of 99t_).
#     Pair quantities (i < j in item order, the spec order): r, rho, e, e_tol, gamma_kk,
#       se_r (sqrt(gamma_kk / N)), z_hand (e / se_r), freed (1 or 0), rank_incl (rank of
#       |z_hand| over all 15 pairs, 1 = largest, ties by smaller i then smaller j), freed_e
#       (only on the freed pairs: the lavaan residual there, explicitly).
#   fixtures/MANIFEST_rescov_fitidx.json (own manifest; fixtures/verify.R entry needed)
#   Read in Stata with delimiters(",") stringcols(_all) and strtoreal().
#
# RUN (repository root):  Rscript fixtures/generate/gen_rescov_fitidx.R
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
MAN  <- file.path("fixtures", "MANIFEST_rescov_fitidx.json")
DATF <- file.path("fixtures", "data", "rescov_long.csv")
PARF <- file.path(OUT, "lavaan_rescov_parameters.csv")

TOL_HAND    <- 1e-12   # [1] raw e
TOL_DIL     <- 1e-10   # [1] thresholds-drop-out identity (99t_)
TOL_TH      <- 1e-5    # [1] threshold convergence of lavaan (99t_)
TOL_REFIT   <- 1e-10   # [r]
TOL_RHO_ABS <- 1e-5    # [3] theta-hat tier on rho (spec 7.2), as 99t_
TOL_RHO_REL <- 1e-4
TOL_G       <- 1e-8    # [3] correlation tier on r, abs and rel, as 99t_
B_BOUND     <- 0.999

FM <- c("chisq.scaled", "df", "baseline.chisq", "baseline.chisq.scaled", "baseline.df",
        "rmsea.scaled", "cfi.scaled", "tli.scaled", "ntotal")      # measure set of 99f_

man0 <- jsonlite::fromJSON(file.path("fixtures", "MANIFEST_rescov.json"))
md5_want <- man0$files[["fixtures/data/rescov_long.csv"]]
md5_got  <- unname(tools::md5sum(DATF))
if (!identical(md5_got, md5_want))                                                   # [i]
  stop("rescov_long.csv md5 ", md5_got, " is not the one MANIFEST_rescov.json records: ", md5_want)

dL <- read.csv(DATF)
stopifnot(identical(names(dL), paste0("y", 1:6)), all(complete.cases(dL)))
dL[] <- lapply(dL, ordered)

f17 <- function(x) ifelse(is.na(x), "", sprintf("%.17g", x))
fit_cell <- function(model, d, std.lv)          # gen_rescov.R, verbatim
  lavaan::sem(model, data = d, ordered = names(d), estimator = "WLSMV", parameterization = "delta",
              test = "scaled.shifted", zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = std.lv)

MODEL <- paste("f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6", "f2 ~~ f1",
               "y4 ~~ y1; y5 ~~ y2; y6 ~~ y3", sep = "; ")
MODEL1 <- paste("f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6", "f2 ~~ f1", "y4 ~~ y1", sep = "; ")
FREED3 <- c("y1~~y4", "y2~~y5", "y3~~y6")   # labels in the item order i < j
CELLS <- list(P4 = list(model = MODEL, std.lv = TRUE, freed = FREED3, df = 5),
              P5 = list(model = MODEL, std.lv = FALSE, freed = FREED3, df = 5),
              P4one = list(model = MODEL1, std.lv = TRUE, freed = "y1~~y4", df = 7))
yn    <- paste0("y", 1:6)

# pair quantities: pair_stats() of 99t_ for one group (column-major lower triangle, i outer)
pair_stats <- function(fit, d) {
  ss <- lavInspect(fit, "sampstat"); im <- lavInspect(fit, "implied")
  Ro <- ss$cov[yn, yn]; Rm <- im$cov[yn, yn]
  lt <- which(lower.tri(Ro), arr.ind = TRUE)
  i <- lt[, 2]; j <- lt[, 1]
  ord <- order(i, j); i <- i[ord]; j <- j[ord]
  lab <- paste0(yn[i], "~~", yn[j])
  G <- unclass(lavInspect(fit, "gamma"))
  stopifnot(all(lab %in% rownames(G)))
  N <- lavInspect(fit, "ntotal")
  r <- Ro[cbind(j, i)]; rho <- Rm[cbind(j, i)]
  rl <- residuals(fit, type = "raw")$cov[yn, yn][cbind(j, i)]
  nz <- vapply(seq_along(i), function(k) sum(table(d[[yn[i[k]]]], d[[yn[j[k]]]]) == 0), 0)
  list(i = i, j = j, lab = lab, r = r, rho = rho, e = r - rho,
       gk = unname(diag(G)[match(lab, rownames(G))]), N = N, rl = rl, nzero = nz,
       th = ss$th - im$th, p = length(yn))
}

ref <- read.csv(PARF, colClasses = "character")
acc <- new.env(); acc$rows <- list(); fm_all <- list()
add_s <- function(cell, q, v) acc$rows[[length(acc$rows) + 1L]] <- data.frame(cell = cell, quantity = q,
  i = NA_integer_, j = NA_integer_, item_i = NA_character_, item_j = NA_character_, value = as.numeric(v))
add_p <- function(cell, q, h, v, keep = rep(TRUE, length(h$i)))
  acc$rows[[length(acc$rows) + 1L]] <- data.frame(cell = cell, quantity = q, i = h$i[keep], j = h$j[keep],
    item_i = yn[h$i[keep]], item_j = yn[h$j[keep]], value = as.numeric(v[keep]))

for (tag in names(CELLS)) {
  cs  <- CELLS[[tag]]
  fit <- fit_cell(cs$model, dL, cs$std.lv)
  if (!isTRUE(lavInspect(fit, "converged"))) stop(tag, ": not converged")             # [c]

  if (tag %in% ref$cell) {                                                            # [r], P4 and P5 only
  pe <- lavaan::parameterEstimates(fit, ci = FALSE)
  pe$label <- paste0(pe$lhs, pe$op, pe$rhs)
  rr <- ref[ref$cell == tag & ref$free == "1", ]
  k  <- match(rr$label, pe$label)
  if (anyNA(k)) stop(tag, ": a committed free row is missing from the refit")
  gr <- max(abs(pe$est[k] / as.numeric(rr$est) - 1), abs(pe$se[k] / as.numeric(rr$se) - 1))
  cat(sprintf("%s refit vs lavaan_rescov_parameters.csv: max relative gap %.2e (%d free rows)\n", tag, gr, nrow(rr)))
  if (!(gr <= TOL_REFIT)) stop(tag, ": the refit is not the committed fit")
  }

  fm <- fitMeasures(fit, c(FM, "npar", "srmr", "srmr_bentler_nomean", "srmr_bentler", "crmr_nomean"))   # [f]
  if (!all(is.finite(fm))) stop(tag, ": a fit measure is not finite")
  if (!(fm[["df"]] == cs$df && fm[["baseline.df"]] == 15 && fm[["ntotal"]] == 1000))
    stop(tag, ": df, baseline.df or ntotal is not the expected ", cs$df, ", 15, 1000")
  fm_all[[tag]] <- fm[FM]

  h <- pair_stats(fit, dL)
  P <- length(h$e); p <- h$p; N <- h$N
  stopifnot(P == 15, p == 6, !anyNA(h$e), !anyNA(h$gk), all(h$gk > 0))
  freed <- as.integer(h$lab %in% cs$freed)
  if (!(sum(freed) == length(cs$freed) && all(cs$freed %in% h$lab)))                  # [2]
    stop(tag, ": the freed pairs are not the expected ones")
  if (any(h$nzero > 0) || any(abs(h$r) >= B_BOUND)) stop(tag, ": a repaired or bound pair (none expected)")
  nf <- sum(freed)

  # [1]
  g_raw <- max(abs(h$e - h$rl))
  mth   <- max(abs(h$th))
  g_dil <- abs(fm[["srmr_bentler"]]^2 * (length(h$th) + P + p) - fm[["srmr"]]^2 * (P + p))
  cat(sprintf("%s [1] raw e gap %.2e, dilution gap %.2e, max threshold residual %.2e\n", tag, g_raw, g_dil, mth))
  stopifnot(g_raw < TOL_HAND, g_dil < TOL_DIL, mth <= TOL_TH)

  # [3] the first-order condition of lavaan, at the e tier of the test
  DE <- (TOL_RHO_ABS + TOL_RHO_REL * abs(h$rho)) + (TOL_G + TOL_G * abs(h$r))
  if (!all(abs(h$e[freed == 1]) <= DE[freed == 1]))
    stop(tag, ": a freed residual of lavaan exceeds the e tier: ", paste(format(h$e[freed == 1]), collapse = " "))

  # SRMR conventions (D6): recorded, not asserted
  e2 <- h$e^2
  srmr_hand <- sqrt(sum(e2) / (P + p)); crmr_hand <- sqrt(sum(e2) / P)
  srmr_nf1  <- sqrt(sum(e2[freed == 0]) / (P + p))
  srmr_nf2  <- sqrt(sum(e2[freed == 0]) / (P + p - nf))
  cand <- c("dwlsmv: all pairs, P + p" = srmr_hand, "freed left out, P + p" = srmr_nf1,
            "freed left out, P + p - k" = srmr_nf2)
  gaps <- abs(cand - fm[["srmr"]])
  cat(sprintf("%s [D6] lavaan srmr %.12f; gap to: %s\n", tag, fm[["srmr"]],
              paste(sprintf("%s %.2e", names(cand), gaps), collapse = "; ")))
  cat(sprintf("%s [D6] srmr of lavaan is closest to: %s (all-pairs hand gap %.2e%s)\n", tag,
              names(cand)[which.min(gaps)], gaps[[1]],
              if (gaps[[1]] > 1e-12) "  ** DIFFERS from the dwlsmv definition: record and assess, do not tune **" else ""))

  se_r <- sqrt(h$gk / N); z <- h$e / se_r
  rank_a <- rep(NA_real_, P); oa <- order(-abs(z), h$i, h$j); rank_a[oa] <- seq_len(P)
  ae_f <- abs(h$e[freed == 1]); ae_n <- abs(h$e[freed == 0])
  az_f <- abs(z[freed == 1]);   az_n <- abs(z[freed == 0])
  srmr_tol <- sqrt(sum(DE^2) / (P + p)); crmr_tol <- sqrt(sum(DE^2) / P)
  cat(sprintf("%s freed e: %s; smallest |e| elsewhere %.3e; |z| freed max %.3e, elsewhere min %.3e; freed ranks %s\n",
              tag, paste(sprintf("%+.3e", h$e[freed == 1]), collapse = " "), min(ae_n), max(az_f), min(az_n),
              paste(rank_a[freed == 1], collapse = " ")))
  cat(sprintf("%s T3 %.4f vs df %g; rmsea %.6f cfi %.6f tli %.6f%s\n", tag, fm[["chisq.scaled"]], fm[["df"]],
              fm[["rmsea.scaled"]], fm[["cfi.scaled"]], fm[["tli.scaled"]],
              if (fm[["chisq.scaled"]] <= fm[["df"]]) "  ** T3 <= df: RMSEA, CFI, TLI sit at their clamps **" else ""))

  for (q in FM) add_s(tag, q, fm[[q]])
  add_s(tag, "npar", fm[["npar"]]); add_s(tag, "N", N); add_s(tag, "p", p); add_s(tag, "P", P)
  add_s(tag, "n_freed", nf)
  for (q in c("srmr", "srmr_bentler_nomean", "srmr_bentler", "crmr_nomean")) add_s(tag, q, fm[[q]])
  add_s(tag, "srmr_hand", srmr_hand); add_s(tag, "crmr_hand", crmr_hand)
  add_s(tag, "srmr_hand_nofreed_Pp", srmr_nf1); add_s(tag, "srmr_hand_nofreed_PpK", srmr_nf2)
  add_s(tag, "srmr_conv_gap", gaps[[1]])
  add_s(tag, "n_thresholds", length(h$th)); add_s(tag, "max_th_resid", mth)
  add_s(tag, "max_abs_e_freed", max(ae_f)); add_s(tag, "min_abs_e_nonfreed", min(ae_n))
  add_s(tag, "max_abs_z_freed", max(az_f)); add_s(tag, "min_abs_z_nonfreed", min(az_n))
  add_s(tag, "freed_last", as.integer(max(az_f) < min(az_n)))
  add_s(tag, "srmr_tol", srmr_tol); add_s(tag, "crmr_tol", crmr_tol)
  add_p(tag, "r", h, h$r); add_p(tag, "rho", h, h$rho); add_p(tag, "e", h, h$e)
  add_p(tag, "e_tol", h, DE); add_p(tag, "gamma_kk", h, h$gk); add_p(tag, "se_r", h, se_r)
  add_p(tag, "z_hand", h, z); add_p(tag, "freed", h, freed); add_p(tag, "rank_incl", h, rank_a)
  add_p(tag, "freed_e", h, h$e, keep = freed == 1)
}

# diagnostic: P4 against P5, lavaan against lavaan (printed, not asserted)
dm <- abs(fm_all$P4 - fm_all$P5) / pmax(1, abs(fm_all$P5))
cat(sprintf("P4 vs P5, every fit measure: max |gap| / max(1, |P5|) %.2e (%s)\n", max(dm), names(dm)[which.max(dm)]))

out <- do.call(rbind, acc$rows); rownames(out) <- NULL
stopifnot(!anyNA(out$value))
out$value <- f17(out$value)
f <- file.path(OUT, "lavaan_rescov_fitidx.csv")
write_csv_lf(out, f, na = "")

write_manifest(MAN, f,
  seeds = "none (deterministic given rescov_long.csv)",
  extra = list(packages = c(
    paste("lavaan", LAVAAN_VER, "(asserted == 0.7.2 at run time)"),
    "generator: fixtures/generate/gen_rescov_fitidx.R (gen_rescov.R is hashed in prereg-p9.md and unchanged)",
    "lavaan call: gen_rescov.R fit_cell() verbatim; P4 std.lv TRUE, P5 std.lv FALSE, P4one (one rescov, y1~~y4; added after measuring that P4 and P5 sit at the RMSEA and CFI clamps) std.lv TRUE; measure set of 99f_lavaan_fitindices.R; pair table of 99t_lavaan_srmr.R",
    "D6: the SRMR convention for freed pairs is recorded (srmr, srmr_hand, srmr_hand_nofreed_*, srmr_conv_gap), not asserted; the dwlsmv definition is all pairs, divisor P + p",
    paste0("data md5 (committed input): rescov_long.csv ", md5_got),
    "stop-the-line: refit reproduces lavaan_rescov_parameters.csv 1e-10 rel; raw e 1e-12; thresholds-drop-out 1e-10; max threshold residual 1e-5; freed |e| of lavaan within the e tier (1e-5 + 1e-4|rho|) + (1e-8 + 1e-8|r|)",
    "Stata tolerances (all existing tiers): fit indices 1e-8 abs + 1e-5 rel (spec 7.2 test-statistic tier, test_fitidx.do 5); rho 1e-5 abs + 1e-4 rel; r 1e-8 abs + rel; e within e_tol; srmr within srmr_tol (99t_)",
    R.version.string)))

cat(sprintf("%s written (%d rows); %s written.\n", f, nrow(out), MAN))
