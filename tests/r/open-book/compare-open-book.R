#!/usr/bin/env Rscript
# Compare Dodo's estimation results with the open-book R oracles.
#
# Method (value-based, so the pairing itself is verified, not assumed):
#  1. Instrument each case's test.do so every estimation command is followed by a
#     dump of e(b) and sqrt(diag(e(V))) (DODOCOEF|k|name|b|se lines).
#  2. Collect coefficient vectors from expected.json (R lm/glm/lm_robust/felm...).
#  3. An oracle model "matches" a Dodo estimation only if EVERY oracle coefficient
#     value is found (within tolerance) among that estimation's coefficients.
#     Names are ignored (R and Stata name factors differently); agreement of a whole
#     coefficient vector cannot happen by chance.
#  4. Standard errors are compared separately on the matched pairs (R's lm_robust
#     default HC2 differs from Stata's `robust` HC1, so SE differences are
#     reported, not hidden).
#
# Usage: Rscript compare-open-book.R [filter-regex]
# Env: DODO_BIN (default target/release/dodo), DODO_OPEN_BOOK_ORACLES, OB_JOBS, OB_OUT.

suppressPackageStartupMessages(library(jsonlite))
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", ".."))
cases_dir <- file.path(root, "tests", "r", "testthat", "open-book-oracles")
pkg <- Sys.getenv("DODO_OPEN_BOOK_ORACLES", file.path(path.expand("~"), ".local/share/dodo-open-book-oracles/dodo-open-book-oracles"))
dodo <- Sys.getenv("DODO_BIN", file.path(root, "target", "release", "dodo"))
out_dir <- Sys.getenv("OB_OUT", "/tmp/ob_out")
jobs <- as.integer(Sys.getenv("OB_JOBS", "4"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
filter <- commandArgs(TRUE)[1]

EST <- paste0("^(reg|regress|areg|xtreg|xtivreg|logit|logistic|probit|ivregress|ivreg2|ivreghdfe|",
              "reghdfe|poisson|ppmlhdfe|glm|tobit|cloglog|ologit|oprobit|mlogit|nbreg|qreg|",
              "teffects|heckman|sureg|stcox|streg|rdrobust|csdid|jwdid|did_imputation|",
              "eventstudyinteract|xtabond|xtdidregress|didregress|binreg|fracreg|biprobit)$")

# ---- 1. instrumentation ----------------------------------------------------
dump_block <- function(k, label) c(
  "capture noisily {",
  sprintf('  display "DODOCMD|%d|%s"', k, label),
  "  matrix __ob_b = e(b)", "  matrix __ob_V = e(V)",
  "  local __ob_n = colsof(__ob_b)", "  local __ob_nm : colfullnames __ob_b",
  "  forvalues __ob_j = 1/`__ob_n' {",
  "    local __ob_c : word `__ob_j' of `__ob_nm'",
  sprintf('    display "DODOCOEF|%d|`__ob_c\'|" %%21.15g __ob_b[1,`__ob_j\'] "|" %%21.15g sqrt(__ob_V[`__ob_j\',`__ob_j\'])', k),
  "  }", "}")

first_cmd <- function(line) {
  s <- sub("^\\s+", "", line)
  repeat {
    s2 <- sub("^(qui(etly)?|noi(sily)?|cap(ture)?|xi\\s*:|eststo\\s*\\w*\\s*:|by\\s+[^:]+:|bysort\\s+[^:]+:|\\w+\\s*:)\\s*", "", s)
    if (identical(s2, s)) break
    s <- s2
  }
  sub("^(\\w+).*$", "\\1", s)
}

instrument <- function(lines) {
  # Estimations inside loops / programs are not instrumented: a static k would be re-used for every
  # iteration (pooling thousands of vectors) and the dump loop would dominate the run time.
  out <- character(); k <- 0L; i <- 1L; n <- length(lines)
  stack <- character(); in_prog <- FALSE
  while (i <= n) {
    stmt_start <- i
    while (grepl("///\\s*$", lines[i]) && i < n) { i <- i + 1L }   # join continuations
    out <- c(out, lines[stmt_start:i])
    joined <- paste(sub("///.*$", "", lines[stmt_start:i]), collapse = " ")
    t <- trimws(joined)
    is_comment <- !nzchar(t) || grepl("^(\\*|//)", t)
    if (!is_comment) {
      if (grepl("^program\\s+(define\\s+)?\\w", t) && !grepl("^program\\s+(dir|drop|list)\\b", t)) in_prog <- TRUE
      if (grepl("^end\\s*$", t)) in_prog <- FALSE
      t_code <- trimws(sub("(//.*|/\\*.*\\*/\\s*)$", "", t))
      closes <- grepl("^\\}", t_code); opens <- grepl("\\{\\s*$", t_code)
      if (closes && length(stack)) stack <- stack[-length(stack)]
      if (opens) stack <- c(stack, if (grepl("^(foreach|forvalues|forv|while)\\b", t_code)) "loop" else "blk")
      if (!in_prog && !("loop" %in% stack) && !closes && !opens && grepl(EST, first_cmd(t), perl = TRUE)) {
        k <- k + 1L
        out <- c(out, dump_block(k, gsub('["`$|]', "", substr(t, 1, 80))))
      }
    }
    i <- i + 1L
  }
  out
}

run_case <- function(case) {
  src <- file.path(pkg, "cases", case)
  wd <- tempfile("dodo-obcmp-"); dir.create(wd)
  file.copy(list.files(src, full.names = TRUE, all.files = FALSE), wd, recursive = TRUE)
  # In-repo repairs (e.g. the `drop if wt82==.` alignment) take precedence over the package copy.
  repo_case <- file.path(cases_dir, case)
  file.copy(list.files(repo_case, pattern = "\\.do$", full.names = TRUE), wd, overwrite = TRUE)
  if (file.exists(file.path(wd, "test_aligned_to_r.do"))) file.copy(file.path(wd, "test_aligned_to_r.do"), file.path(wd, "test.do"), overwrite = TRUE)
  tdo <- file.path(wd, "test.do")
  extra_ado <- Sys.getenv("DODO_EXTRA_ADOPATH")  # optional local-only dirs (e.g. community ado not shipped with Dodo)
  pre <- character()
  if (nzchar(extra_ado)) {
    ado_dst <- file.path(wd, ".extra_ado")
    dir.create(ado_dst, showWarnings = FALSE)
    for (d in strsplit(extra_ado, ":")[[1]]) {
      if (dir.exists(d)) file.copy(list.files(d, full.names = TRUE), ado_dst, recursive = TRUE)
    }
    pre <- 'adopath + ".extra_ado"'
  }
  writeLines(c(pre, instrument(readLines(tdo, warn = FALSE))), tdo)
  log <- file.path(out_dir, paste0(gsub("/", "__", case), ".log"))
  owd <- setwd(wd)
  on.exit({
    setwd(owd)
    unlink(wd, recursive = TRUE)
  }, add = TRUE)
  st <- system2(dodo, c("run", "test.do", "--no-color", "--no-profile", "--sandbox",
                        "--workdir", ".", "--timeout-secs", "60", "--allow-gui-noop"),
                stdout = log, stderr = log)
  st
}

# ---- 2. Dodo results ---------------------------------------------------------
parse_log <- function(log) {
  l <- readLines(log, warn = FALSE)
  d <- grep("^DODOCOEF\\|", l, value = TRUE)
  cmd <- grep("^DODOCMD\\|", l, value = TRUE)
  ests <- list()
  if (length(d)) {
    p <- strsplit(d, "|", fixed = TRUE)
    df <- data.frame(k = as.integer(vapply(p, `[`, "", 2)), name = vapply(p, `[`, "", 3),
                     b = as.numeric(vapply(p, `[`, "", 4)), se = as.numeric(vapply(p, `[`, "", 5)),
                     stringsAsFactors = FALSE)
    for (k in unique(df$k)) {
      c1 <- sub("^DODOCMD\\|\\d+\\|", "", grep(sprintf("^DODOCMD\\|%d\\|", k), cmd, value = TRUE)[1])
      ests[[length(ests) + 1L]] <- list(k = k, cmd = c1, df = df[df$k == k, ])
    }
  }
  list(ests = ests, errored = any(grepl("^Error", l)),
       timed_out = any(grepl("timed out", l)))
}

# ---- 3. Oracle coefficient vectors ----------------------------------------
num <- function(x) if (is.null(x)) NA_real_ else suppressWarnings(as.numeric(x))
is_coef_vec <- function(x) is.list(x) && length(x) >= 1 && !is.null(names(x)) &&
  all(vapply(x, function(z) is.numeric(z) && length(z) == 1L || is.null(z), NA))
collect <- function(node, path = "results", out = list()) {
  if (!is.list(node)) return(out)
  nms <- names(node)
  if (!is.null(nms) && "coefficients" %in% nms) {
    co <- node$coefficients
    if (is.list(co) && length(co)) {
      if (is_coef_vec(co)) {
        b <- vapply(co, num, 0); se <- rep(NA_real_, length(b)); names(se) <- names(b)
        ct <- node$coef_table
        if (is.list(ct)) for (nm in intersect(names(ct), names(b))) {
          se[nm] <- num(ct[[nm]][["Std. Error"]] %||% ct[[nm]][["Std.Error"]] %||% ct[[nm]][[2]])
        }
      } else {  # named list of lists with Estimate / Std. Error
        b <- vapply(co, function(z) num(z[["Estimate"]] %||% z[[1]]), 0)
        se <- vapply(co, function(z) num(z[["Std. Error"]] %||% z[[2]]), 0)
      }
      out[[length(out) + 1L]] <- list(path = path, class = paste(node$class, collapse = "/"),
                                      b = b, se = se, nobs = num(node$nobs))
    }
    return(out)
  }
  if (path != "results" && is_coef_vec(node) && length(node) >= 2 &&
      grepl("models", path)) {  # glm-style: model node is the coefficient vector itself
    b <- vapply(node, num, 0)
    out[[length(out) + 1L]] <- list(path = path, class = "coefvec", b = b,
                                    se = rep(NA_real_, length(b)), nobs = NA_real_)
    return(out)
  }
  for (nm in nms) out <- collect(node[[nm]], paste0(path, "/", nm), out)
  out
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- 4. Matching ------------------------------------------------------------
rel <- function(a, b) abs(a - b) / pmax(abs(b), 1e-8)
match_model <- function(o, ests) {
  ob <- o$b[is.finite(o$b)]
  if (!length(ob)) return(NULL)
  best <- NULL
  for (e in ests) {
    d <- e$df; avail <- rep(TRUE, nrow(d)); idx <- rep(NA_integer_, length(ob)); rr <- rep(NA_real_, length(ob))
    for (j in seq_along(ob)) {
      r <- ifelse(avail, rel(d$b, ob[j]), Inf)
      m <- which.min(r)
      if (length(m) && r[m] <= 1e-3) { idx[j] <- m; avail[m] <- FALSE; rr[j] <- r[m] }
    }
    cov <- mean(!is.na(idx)); maxrel <- if (all(is.na(rr))) Inf else max(rr, na.rm = TRUE)
    if (is.null(best) || cov > best$cov || (cov == best$cov && maxrel < best$maxrel))
      best <- list(e = e, idx = idx, cov = cov, maxrel = maxrel, unmatched = names(ob)[is.na(idx)])
  }
  best
}
tier <- function(r) ifelse(r <= 1e-9, "exact(1e-9)", ifelse(r <= 1e-6, "tight(1e-6)", "loose(1e-3)"))

compare_case <- function(case) {
  exp <- tryCatch(fromJSON(file.path(cases_dir, case, "expected.json"), simplifyVector = FALSE), error = function(e) NULL)
  log <- file.path(out_dir, paste0(gsub("/", "__", case), ".log"))
  if (is.null(exp) || !file.exists(log)) return(NULL)
  res <- parse_log(log)
  mods <- collect(exp$results)
  if (!length(mods)) return(data.frame(case = case, oracle = NA, n_coef = NA, status = "no coefficient-shaped oracle",
                                       tier = NA, se = NA, dodo_cmd = NA, stringsAsFactors = FALSE))
  do.call(rbind, lapply(mods, function(o) {
    m <- match_model(o, res$ests)
    if (is.null(m) || m$cov == 0) {
      why <- if (!length(res$ests)) (if (res$timed_out) "dodo timed out" else if (res$errored) "dodo error" else "no estimation captured") else "ABSENT (<50% of coefs in any Dodo estimation)"
      return(data.frame(case = case, oracle = o$path, n_coef = sum(is.finite(o$b)), status = why,
                        tier = NA, se = NA, dodo_cmd = NA, stringsAsFactors = FALSE))
    }
    ok <- !is.na(m$idx)
    if (m$cov < 1) {
      # Different base categories (R default first level vs Stata ib(last)) re-parametrize
      # factor dummies and the intercept. Verify that every unmatched oracle coefficient is an
      # exact sum or difference of two Dodo coefficients from the same estimation.
      un <- which(is.na(m$idx)); d <- c(m$e$df$b, 0);  expl <- logical(length(un))
      for (q in seq_along(un)) {
        u <- o$b[is.finite(o$b)][un[q]]
        for (a in seq_along(d)) for (b2 in seq_along(d)) if (a != b2) {
          if (rel(d[a] - d[b2], u) < 1e-6 || rel(d[a] + d[b2], u) < 1e-6) expl[q] <- TRUE
        }
        if (!expl[q] && length(d) <= 30) {  # intercept shift: sum of up to 5 Dodo coefficients (non-negative combos)
          for (kk in 1:5) { cb <- utils::combn(length(d), kk); if (any(rel(colSums(matrix(d[cb], nrow = kk)), u) < 1e-6)) { expl[q] <- TRUE; break } }
        }
        if (!expl[q] && length(d) <= 40) {  # intercept shifts: sum of up to 3 signed Dodo coefficients
          for (a in seq_along(d)) for (b2 in seq_along(d)) for (c3 in seq_along(d)) if (a < b2 && b2 < c3) {
            for (sg in list(c(1,1,1), c(1,1,-1), c(1,-1,1), c(-1,1,1), c(1,-1,-1), c(-1,1,-1), c(-1,-1,1)))
              if (rel(sum(sg * d[c(a, b2, c3)]), u) < 1e-6) expl[q] <- TRUE
          }
        }
        if (abs(u) < 1e-12) expl[q] <- FALSE
      }
      st <- if (all(expl)) sprintf("REPARAM verified (%d matched, %d explained by sum/diff)", sum(ok), length(un))
            else sprintf("%s %d/%d (%d unexplained)", if (m$cov < 0.5) "ABSENT" else "PARTIAL", sum(ok), length(ok), sum(!expl))
      return(data.frame(case = case, oracle = o$path, n_coef = length(ok), status = st, tier = tier(m$maxrel),
                        se = paste("unmatched:", paste(head(m$unmatched[!expl], 4), collapse = ",")),
                        dodo_cmd = m$e$cmd, stringsAsFactors = FALSE))
    }
    se_o <- o$se[is.finite(o$b)]; se_d <- m$e$df$se[m$idx]
    sest <- if (all(is.na(se_o))) "oracle has no SE" else {
      r <- rel(se_d, se_o); r <- r[is.finite(r)]
      if (!length(r)) "n/a" else if (max(r) <= 1e-6) "SE match(1e-6)" else if (max(r) <= 1e-3) "SE close(1e-3)" else
        sprintf("SE DIFFER (median ratio %.4f)", median(se_d[is.finite(se_o)] / se_o[is.finite(se_o)], na.rm = TRUE))
    }
    data.frame(case = case, oracle = o$path, n_coef = length(m$idx), status = "COEF MATCH",
               tier = tier(m$maxrel), se = sest, dodo_cmd = m$e$cmd, stringsAsFactors = FALSE)
  }))
}

# ---- main ---------------------------------------------------------------------
man <- read.csv(file.path(cases_dir, "manifest.csv"), stringsAsFactors = FALSE)
val <- read.csv(file.path(cases_dir, "validation.csv"), stringsAsFactors = FALSE, check.names = FALSE)
cases <- man$case[man$oracle_ready == "yes"]
cases <- cases[cases %in% val$case[val$original_run == "completed" | val$repaired_run == "completed"]]
if (!is.na(filter)) cases <- cases[grepl(filter, cases)]
cat("running", length(cases), "cases with", dodo, "\n")
if (!nzchar(Sys.getenv("OB_SKIP_RUN"))) {
  invisible(parallel::mclapply(cases, function(c) tryCatch(run_case(c), error = function(e) NA), mc.cores = jobs))
}
rep <- do.call(rbind, lapply(cases, compare_case))
# Oracle objects the case's own R script never assigns are leftovers from predecessor
# scripts (the harvest kept earlier objects); they are not evidence about this test.do.
defined_in_r <- function(case, obj) {
  rf <- file.path(cases_dir, case, "original.R")
  if (!file.exists(rf)) return(NA)
  src <- paste(readLines(rf, warn = FALSE), collapse = "\n")
  grepl(paste0("(^|[^A-Za-z0-9_.])", gsub(".", "\\.", obj, fixed = TRUE), "\\s*(<-|=[^=]|->)"), src) ||
    grepl(paste0("->\\s*", gsub(".", "\\.", obj, fixed = TRUE), "(\\b|$)"), src)
}
leftover <- function(d, depth_name) {
  nm <- vapply(strsplit(d$oracle, "/"), function(p) p[length(p)], "")
  vapply(seq_len(nrow(d)), function(k) isFALSE(defined_in_r(d$case[k], nm[k])), NA)
}
lo <- grepl("^(ABSENT|PARTIAL)", rep$status) & leftover(rep)
rep$status[lo] <- paste("LEFTOVER (not assigned in this case's R script):", rep$status[lo])
write.csv(rep, file.path(out_dir, "comparison.csv"), row.names = FALSE)
print(table(rep$status, useNA = "ifany"))
cat("\n"); print(table(rep$tier[rep$status == "COEF MATCH"], rep$se[rep$status == "COEF MATCH"]))

# ---- 5. Scalar oracles (numeric_objects) --------------------------------------
# Weaker evidence than a whole coefficient vector: a single scalar from the R script
# (e.g. an IV estimate or ATE) is looked up among every coefficient and standard error
# Dodo produced in the case. Trivial values (integers, |x| < 1e-6) are skipped.
scalars <- function(node, path = "", out = list()) {
  if (is.numeric(node) && length(node) == 1L && is.finite(node)) {
    out[[length(out) + 1L]] <- list(path = path, v = as.numeric(node))
  } else if (is.list(node)) for (nm in names(node)) out <- scalars(node[[nm]], paste0(path, "/", nm), out)
  out
}
scalar_case <- function(case) {
  exp <- tryCatch(fromJSON(file.path(cases_dir, case, "expected.json"), simplifyVector = FALSE), error = function(e) NULL)
  log <- file.path(out_dir, paste0(gsub("/", "__", case), ".log"))
  if (is.null(exp) || !file.exists(log) || is.null(exp$results$numeric_objects)) return(NULL)
  ests <- parse_log(log)$ests
  pool <- do.call(rbind, lapply(ests, function(e) data.frame(v = c(e$df$b, e$df$se), cmd = e$cmd, stringsAsFactors = FALSE)))
  sc <- scalars(exp$results$numeric_objects)
  sc <- Filter(function(z) abs(z$v) >= 1e-6 && abs(z$v - round(z$v)) > 1e-9, sc)
  if (!length(sc)) return(NULL)
  do.call(rbind, lapply(sc, function(z) {
    hit <- if (!is.null(pool)) which(rel(pool$v, z$v) <= 1e-6) else integer()
    data.frame(case = case, oracle = paste0("numeric_objects", z$path), status = if (length(hit)) "SCALAR FOUND" else "scalar not found",
               dodo_cmd = if (length(hit)) pool$cmd[hit[1]] else NA, stringsAsFactors = FALSE)
  }))
}
srep <- do.call(rbind, lapply(cases, scalar_case))
if (!is.null(srep)) {
  write.csv(srep, file.path(out_dir, "scalars.csv"), row.names = FALSE)
  cat("\nScalar oracles (weak evidence):\n"); print(table(srep$status))
}
cat("\nModel oracles by status:\n"); print(table(sub("^(PARTIAL|REPARAM|ABSENT|LEFTOVER).*", "\\1", rep$status)))

# ---- 6. Baseline (regression lock) ------------------------------------------
# baseline.csv records which oracle models matched Dodo and how well. With
# OB_CHECK_BASELINE=1 the script exits non-zero if a previously matched model no longer
# matches (or its coefficient tier / SE status got worse). OB_WRITE_BASELINE=1 rewrites it.
bl_path <- file.path(root, "tests", "r", "open-book", "baseline.csv")
cols <- c("case", "oracle", "status", "tier", "se")
if (nzchar(Sys.getenv("OB_WRITE_BASELINE"))) {
  if (!is.na(filter)) stop("refusing OB_WRITE_BASELINE=1 with a case filter; run unfiltered to update baseline.csv")
  b <- rep[, cols]; b$status <- sub(" \\(.*$", "", b$status); b$se <- ifelse(grepl("^unmatched", b$se), NA, b$se)
  write.csv(b, bl_path, row.names = FALSE); cat("baseline written\n")
}
if (nzchar(Sys.getenv("OB_CHECK_BASELINE")) && file.exists(bl_path)) {
  b <- read.csv(bl_path, stringsAsFactors = FALSE)
  if (!is.na(filter)) b <- b[grepl(filter, b$case), ]
  key <- function(d) paste(d$case, d$oracle)
  now <- rep[match(key(b), key(rep)), ]
  rank <- c("exact(1e-9)" = 3, "tight(1e-6)" = 2, "loose(1e-3)" = 1)
  norm_status <- function(x) sub(" \\(.*$", "", x)
  se_rank <- function(x) ifelse(grepl("^SE match", x), 3, ifelse(grepl("^SE close", x), 2, ifelse(grepl("^SE DIFFER", x), 1, NA)))
  locked <- b$status %in% c("COEF MATCH", "REPARAM verified")
  now_status <- norm_status(now$status)
  worse_tier <- !is.na(b$tier) & !is.na(rank[now$tier]) & rank[now$tier] < rank[b$tier]
  worse_se <- !is.na(se_rank(b$se)) & (is.na(se_rank(now$se)) | se_rank(now$se) < se_rank(b$se))
  bad <- locked & (is.na(now_status) | now_status != b$status | worse_tier | worse_se)
  if (any(bad)) { cat("REGRESSIONS vs baseline:\n"); print(data.frame(b[bad, c("case", "oracle", "status", "tier", "se")], now = now_status[bad]), row.names = FALSE); quit(status = 1) }
  cat("baseline check passed:", sum(locked), "locked models (coefficient/reparam/SE) unchanged or better\n")
}
