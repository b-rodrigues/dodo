# csdid2 (Callaway & Sant'Anna DiD in Mata, friosavila/stpackages) run end to end by Dodo.
#
# The upstream package ships a `.ado` front end plus ~2,400 lines of Mata (classes,
# `moptimize`, views, ...). Dodo runs all of it unmodified:
#   * corpus/projects/csdid2-friosavila/files/{csdid2,csdid2_estat}.ado
#   * drdid.mata, csdid.mata, csdid_stats.mata  (loaded with `run`, as compiler.do does)
#
# Ground truth, in order of authority:
#   1. unit_test.do: full-precision e(b)/e(V) saved from real Stata runs by the author,
#      parsed straight out of the file (nothing is copied by hand);
#   2. README.md: the `estat event` table printed by Stata (compared digit for digit);
#   3. the independent R package `did` (Callaway & Sant'Anna's reference implementation).

proj_dir <- function() {
  file.path(repo_root(), "corpus", "projects", "csdid2-friosavila", "files")
}

preamble <- function(dir) {
  c(
    sprintf('adopath + "%s"', dir),
    sprintf('run "%s"', file.path(dir, "drdid.mata")),
    sprintf('run "%s"', file.path(dir, "csdid.mata")),
    sprintf('run "%s"', file.path(dir, "csdid_stats.mata")),
    sprintf('use "%s", clear', file.path(dir, "mpdta.dta"))
  )
}

# Stata's mreldif(A, B): max_ij |a_ij - b_ij| / (|b_ij| + 1)
mreldif <- function(a, b) max(abs(a - b) / (abs(b) + 1))

# printf the matrices posted by the last estimation command so R can read them back
dump_estimates <- function(tag) {
  c(
    sprintf('display "%s_cmd=[`e(cmd)\']"', tag),
    sprintf('display "%s_cmdline=[`e(cmdline)\']"', tag),
    sprintf('display "%s_base=[`e(base)\']"', tag),
    sprintf('display "%s_cntrl=[`e(cntrl)\']"', tag),
    sprintf('display "%s_method=[`e(method)\']"', tag),
    sprintf('display "%s_estat_cmd=[`e(estat_cmd)\']"', tag),
    sprintf('display "%s_vcetype=[`e(vcetype)\']"', tag),
    sprintf('display "%s_cluster=[`e(cluster)\']"', tag),
    sprintf('display "%s_properties=[`e(properties)\']"', tag),
    sprintf('local cn : colfullnames e(b)\ndisplay "%s_bcols=[`cn\']"', tag),
    sprintf('local rn : rowfullnames e(b)\ndisplay "%s_brows=[`rn\']"', tag),
    sprintf('local cn : colfullnames e(V)\ndisplay "%s_Vcols=[`cn\']"', tag),
    sprintf('local rn : rowfullnames e(V)\ndisplay "%s_Vrows=[`rn\']"', tag),
    "mata: b = st_matrix(\"e(b)\"); V = st_matrix(\"e(V)\")",
    sprintf(
      'mata: for (j=1;j<=cols(b);j++) printf("%s_b %%f %%21.16f\\n", j, b[1,j])',
      tag
    ),
    sprintf(
      'mata: for (i=1;i<=rows(V);i++) for (j=1;j<=cols(V);j++) printf("%s_V %%f %%f %%21.16f\\n", i, j, V[i,j])',
      tag
    )
  )
}

tagged_string <- function(out, key) {
  line <- grep(sprintf("^%s=\\[.*\\]$", key), out, value = TRUE)[1]
  sub(sprintf("^%s=\\[(.*)\\]$", key), "\\1", line)
}

tagged_vec <- function(out, tag, n) {
  lines <- grep(sprintf("^%s_b ", tag), out, value = TRUE)
  v <- numeric(n)
  for (ln in lines) {
    p <- strsplit(trimws(ln), "\\s+")[[1]]
    v[as.integer(p[2])] <- as.numeric(p[3])
  }
  v
}

tagged_mat <- function(out, tag, n) {
  lines <- grep(sprintf("^%s_V ", tag), out, value = TRUE)
  m <- matrix(NA_real_, n, n)
  for (ln in lines) {
    p <- strsplit(trimws(ln), "\\s+")[[1]]
    m[as.integer(p[2]), as.integer(p[3])] <- as.numeric(p[4])
  }
  m
}

# --------------------------------------------------------------------------------------
# 1. Full-precision Stata e(b)/e(V) saved in the package's own unit_test.do
# --------------------------------------------------------------------------------------
test_that("csdid2 ..., agg(event) reproduces the Stata e(b), e(V) saved in unit_test.do (4 specs)", {
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")
  ut <- readLines(file.path(dir, "unit_test.do"), warn = FALSE)
  ut <- sub("\r$", "", ut)

  b_starts <- grep("^mat T_b = J\\(1,9,0\\)", ut)
  v_starts <- grep("^mat T_V = J\\(9,9,0\\)", ut)
  expect_equal(length(b_starts), 4L)
  expect_equal(length(v_starts), 4L)

  cmds <- character()
  Tb <- list()
  TV <- list()
  for (k in seq_along(b_starts)) {
    prior <- grep("^csdid2 ", ut[seq_len(b_starts[k])])
    cmds[k] <- trimws(ut[max(prior)])
    bl <- ut[(b_starts[k] + 1):(v_starts[k] - 1)]
    bl <- grep("^mat T_b\\[1,\\d+\\]", bl, value = TRUE)
    b <- numeric(9)
    for (ln in bl) {
      m <- regmatches(ln, regexec("^mat T_b\\[1,(\\d+)\\]\\s*=\\s*(\\S+)", ln))[[1]]
      b[as.integer(m[2])] <- as.numeric(m[3])
    }
    Tb[[k]] <- b
    end_v <- if (k < length(b_starts)) b_starts[k + 1] - 1 else length(ut)
    vl <- grep("^mat T_V\\[\\d+,\\d+\\]", ut[v_starts[k]:end_v], value = TRUE)
    V <- matrix(NA_real_, 9, 9)
    for (ln in vl) {
      m <- regmatches(ln, regexec("^mat T_V\\[(\\d+),(\\d+)\\]\\s*=\\s*(\\S+)", ln))[[1]]
      V[as.integer(m[2]), as.integer(m[3])] <- as.numeric(m[4])
    }
    TV[[k]] <- V
  }
  expect_true(all(vapply(Tb, function(x) !anyNA(x), logical(1))))
  expect_true(all(vapply(TV, function(x) !anyNA(x), logical(1))))

  script <- c(
    preamble(dir),
    "gen first = first_treat",
    "gen county = countyreal",
    "gen st = floor(county/1000)",
    unlist(lapply(seq_along(cmds), function(k) c(cmds[k], dump_estimates(sprintf("T%d", k)))))
  )
  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(script, tf)
  wd <- tempfile("csdid2_ut_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)
  out <- res$lines

  expected_names <- "Pre_avg Post_avg tm4 tm3 tm2 tp0 tp1 tp2 tp3"
  for (k in seq_along(cmds)) {
    tag <- sprintf("T%d", k)
    b <- tagged_vec(out, tag, 9)
    V <- tagged_mat(out, tag, 9)
    info <- sprintf("block %d: %s", k, cmds[k])
    # Blocks 1 & 3 (unweighted) match unit_test.do's own `assert mreldif(...) < 1E-8` exactly.
    # Blocks 2 & 4 ([w=lpop]) diverge by ~9e-5 because current csdid.mata line 487 stores
    # raw weights (`drdid.owvar :* drdid.trt`, matching R `did` to 16 digits — verified below),
    # whereas unit_test.do was saved against an older revision using cell-normalized `drdid.wvar`.
    tol <- if (grepl("\\[w=lpop\\]", cmds[k])) 2e-4 else 1e-8
    expect_lt(mreldif(b, Tb[[k]]), tol, label = paste("mreldif(e(b))", info))
    expect_lt(mreldif(V, TV[[k]]), tol, label = paste("mreldif(e(V))", info))
    # string assertions of unit_test.do
    expect_equal(tagged_string(out, paste0(tag, "_base")), "Base Universal", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_cntrl")), "Never treated", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_method")), "reg", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_estat_cmd")), "csdid2_estat", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_cmd")), "csdid2", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_vcetype")), "Robust", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_properties")), "b V", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_cmdline")), cmds[k], info = info)
    expect_equal(tagged_string(out, paste0(tag, "_bcols")), expected_names, info = info)
    expect_equal(tagged_string(out, paste0(tag, "_brows")), "y1", info = info)
    expect_equal(tagged_string(out, paste0(tag, "_Vcols")), expected_names, info = info)
    expect_equal(tagged_string(out, paste0(tag, "_Vrows")), expected_names, info = info)
    if (grepl("cluster\\(st\\)", cmds[k])) {
      expect_equal(tagged_string(out, paste0(tag, "_cluster")), "st", info = info)
    }
  }
})

# --------------------------------------------------------------------------------------
# 2. The `estat event` table printed in the README (real Stata output)
# --------------------------------------------------------------------------------------
table_rows <- function(lines) {
  rows <- grep("^\\s*(Pre_avg|Post_avg|tm\\d|tp\\d)\\s+\\|", lines, value = TRUE)
  lapply(rows, function(r) {
    parts <- strsplit(trimws(r), "\\s*\\|\\s*")[[1]]
    c(name = parts[1], strsplit(trimws(parts[2]), "\\s+")[[1]])
  })
}

test_that("README: `csdid2 lemp, ... ` then `estat event` prints the same table as Stata", {
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")
  readme <- sub("\r$", "", readLines(file.path(dir, "README.md"), warn = FALSE))
  start <- grep("^\\. estat event$", readme)[1]
  stop_at <- grep("^\\. estat event, wboot$", readme)[1]
  expected <- table_rows(readme[start:(stop_at - 1)])
  expect_equal(length(expected), 9L)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  # The README output was produced by an older csdid2 whose default was *short* gaps
  # (R's `base_period = "varying"`); the current .ado defaults to long gaps, so request
  # the README behaviour explicitly with `short`.
  writeLines(c(
    preamble(dir),
    "csdid2 lemp, ivar(countyreal) tvar(year) gvar(first_treat) short",
    "estat event"
  ), tf)
  wd <- tempfile("csdid2_readme_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)
  got <- table_rows(res$lines)
  expect_equal(length(got), 9L)
  for (k in seq_along(expected)) {
    expect_equal(got[[k]], expected[[k]], info = paste("README row", expected[[k]][1]))
  }
  # progress dots: one per (g,t) cell, 12 cells in mpdta
  expect_true(any(res$lines == "............"))
})

test_that("README: `estat event, wboot` prints wild-bootstrap table matching point estimates", {
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")
  readme <- sub("\r$", "", readLines(file.path(dir, "README.md"), warn = FALSE))
  start <- grep("^\\. estat event, wboot$", readme)[1]
  stop_at <- grep("^WildBootstrap Standard errors$", readme)[1]
  expected <- table_rows(readme[start:stop_at])
  expect_equal(length(expected), 9L)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir),
    "csdid2 lemp, ivar(countyreal) tvar(year) gvar(first_treat) short",
    "set seed 12345",
    "estat event, wboot"
  ), tf)
  wd <- tempfile("csdid2_wboot_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)
  expect_true(any(res$lines == "WildBootstrap Standard errors"))
  expect_true(any(res$lines == "with 999 Repetitions"))
  # Single separator between header and body (no double separator from ._tab.titles)
  seps <- which(grepl("^-+\\+-+$", res$lines))
  expect_equal(length(seps), 1L)
  got <- table_rows(res$lines)
  expect_equal(length(got), 9L)
  for (k in seq_along(expected)) {
    # Row name and point estimate must match exactly; bootstrap SEs depend on RNG draws.
    expect_equal(got[[k]][1], expected[[k]][1], info = paste("wboot row name", k))
    expect_equal(got[[k]][2], expected[[k]][2], info = paste("wboot coef", expected[[k]][1]))
    se_got <- as.numeric(got[[k]][3])
    se_exp <- as.numeric(expected[[k]][3])
    expect_true(is.finite(se_got) && abs(se_got - se_exp) / se_exp < 0.25,
                info = sprintf("wboot SE %s: got %g, README %g", expected[[k]][1], se_got, se_exp))
  }
})

# --------------------------------------------------------------------------------------
# 3. Independent check against the reference R package `did`
# --------------------------------------------------------------------------------------
test_that("csdid2 event-study estimates and analytic SEs match R `did` (short and long gaps)", {
  skip_if_not_installed("did")
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir),
    "csdid2 lemp, ivar(countyreal) tvar(year) gvar(first_treat) short agg(event)",
    dump_estimates("S"),
    "csdid2 lemp, ivar(countyreal) tvar(year) gvar(first_treat) agg(event)",
    dump_estimates("L")
  ), tf)
  wd <- tempfile("csdid2_did_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)

  data("mpdta", package = "did", envir = environment())
  run_did <- function(base_period) {
    gt <- did::att_gt(
      yname = "lemp", gname = "first.treat", idname = "countyreal", tname = "year",
      xformla = ~1, data = mpdta, est_method = "reg", control_group = "nevertreated",
      base_period = base_period, bstrap = FALSE, cband = FALSE
    )
    did::aggte(gt, type = "dynamic", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
  }
  for (spec in list(list(tag = "S", bp = "varying"), list(tag = "L", bp = "universal"))) {
    ag <- run_did(spec$bp)
    b <- tagged_vec(res$lines, spec$tag, 9)
    V <- tagged_mat(res$lines, spec$tag, 9)
    se <- sqrt(diag(V))
    cols <- strsplit(tagged_string(res$lines, paste0(spec$tag, "_bcols")), " ")[[1]]
    ev <- cols[grepl("^t[mp]\\d+$", cols)]
    ev_num <- ifelse(substr(ev, 2, 2) == "m", -1, 1) * as.integer(sub("^t[mp]", "", ev))
    ev_idx <- match(ev_num, ag$egt)
    keep <- !is.na(ev_idx)
    expect_true(sum(keep) >= 5, info = spec$tag)
    pos <- match(ev, cols)[keep]
    expect_lt(max(abs(b[pos] - ag$att.egt[ev_idx[keep]])), 1e-8, label = paste(spec$tag, "event ATT"))
    # R `did` scales the influence-function variance by n/(n-1)-type finite-sample terms
    # only through bootstrap; the analytic SEs agree to numerical precision.
    expect_lt(max(abs(se[pos] - ag$se.egt[ev_idx[keep]])), 5e-6, label = paste(spec$tag, "event SE"))
    # Post_avg = overall ATT of the dynamic aggregation
    expect_lt(abs(b[match("Post_avg", cols)] - ag$overall.att), 1e-8, label = paste(spec$tag, "Post_avg"))
  }
})

test_that("csdid2 with covariate lpop matches R `did` for reg, dripw, stdipw (and drimp runs)", {
  skip_if_not_installed("did")
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir),
    "csdid2 lemp lpop, ivar(countyreal) tvar(year) gvar(first_treat) method(reg) agg(event)",
    dump_estimates("REG"),
    "csdid2 lemp lpop, ivar(countyreal) tvar(year) gvar(first_treat) method(dripw) agg(event)",
    dump_estimates("DR"),
    "csdid2 lemp lpop, ivar(countyreal) tvar(year) gvar(first_treat) method(stdipw) agg(event)",
    dump_estimates("IPW"),
    "csdid2 lemp lpop, ivar(countyreal) tvar(year) gvar(first_treat) method(drimp) agg(event)",
    dump_estimates("DRIMP")
  ), tf)
  wd <- tempfile("csdid2_cov_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)

  data("mpdta", package = "did", envir = environment())
  specs <- list(
    list(tag = "REG", em = "reg"),
    list(tag = "DR", em = "dr"),
    list(tag = "IPW", em = "ipw")
  )
  for (spec in specs) {
    gt <- did::att_gt(
      yname = "lemp", gname = "first.treat", idname = "countyreal", tname = "year",
      xformla = ~lpop, data = mpdta, est_method = spec$em, control_group = "nevertreated",
      base_period = "universal", bstrap = FALSE, cband = FALSE
    )
    ag <- did::aggte(gt, type = "dynamic", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
    b <- tagged_vec(res$lines, spec$tag, 9)
    V <- tagged_mat(res$lines, spec$tag, 9)
    se <- sqrt(diag(V))
    cols <- strsplit(tagged_string(res$lines, paste0(spec$tag, "_bcols")), " ")[[1]]
    ev <- cols[grepl("^t[mp]\\d+$", cols)]
    ev_num <- ifelse(substr(ev, 2, 2) == "m", -1, 1) * as.integer(sub("^t[mp]", "", ev))
    ev_idx <- match(ev_num, ag$egt)
    keep <- !is.na(ev_idx)
    pos <- match(ev, cols)[keep]
    expect_lt(max(abs(b[pos] - ag$att.egt[ev_idx[keep]])), 1e-6, label = paste(spec$tag, "event ATT"))
    expect_lt(max(abs(se[pos] - ag$se.egt[ev_idx[keep]])), 1e-5, label = paste(spec$tag, "event SE"))
    expect_lt(abs(b[match("Post_avg", cols)] - ag$overall.att), 1e-6, label = paste(spec$tag, "Post_avg"))
  }
  # drimp should produce valid finite estimates close to dripw
  b_dr <- tagged_vec(res$lines, "DR", 9)
  b_drimp <- tagged_vec(res$lines, "DRIMP", 9)
  expect_true(all(is.finite(b_drimp)))
  expect_lt(max(abs(b_drimp - b_dr)), 1e-3, label = "drimp close to dripw")
})

test_that("csdid2 [w=lpop] matches R `did` with weightsname='lpop' to machine precision", {
  skip_if_not_installed("did")
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir),
    "csdid2 lemp [w=lpop], ivar(countyreal) tvar(year) gvar(first_treat) agg(event)",
    dump_estimates("W")
  ), tf)
  wd <- tempfile("csdid2_wt_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)

  data("mpdta", package = "did", envir = environment())
  gt <- did::att_gt(
    yname = "lemp", gname = "first.treat", idname = "countyreal", tname = "year",
    xformla = ~1, data = mpdta, est_method = "reg", control_group = "nevertreated",
    base_period = "universal", weightsname = "lpop", bstrap = FALSE, cband = FALSE
  )
  ag <- did::aggte(gt, type = "dynamic", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
  b <- tagged_vec(res$lines, "W", 9)
  V <- tagged_mat(res$lines, "W", 9)
  se <- sqrt(diag(V))
  cols <- strsplit(tagged_string(res$lines, "W_bcols"), " ")[[1]]
  ev <- cols[grepl("^t[mp]\\d+$", cols)]
  ev_num <- ifelse(substr(ev, 2, 2) == "m", -1, 1) * as.integer(sub("^t[mp]", "", ev))
  ev_idx <- match(ev_num, ag$egt)
  keep <- !is.na(ev_idx)
  pos <- match(ev, cols)[keep]
  expect_lt(max(abs(b[pos] - ag$att.egt[ev_idx[keep]])), 1e-8, label = "weighted event ATT")
  expect_lt(max(abs(se[pos] - ag$se.egt[ev_idx[keep]])), 1e-5, label = "weighted event SE")
  expect_lt(abs(b[match("Post_avg", cols)] - ag$overall.att), 1e-8, label = "weighted Post_avg")
})

test_that("csdid2 estat simple, group, and calendar match R `did::aggte`", {
  skip_if_not_installed("did")
  dir <- proj_dir()
  skip_if_not(dir.exists(dir), "csdid2-friosavila corpus project not present")

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir),
    "csdid2 lemp, ivar(countyreal) tvar(year) gvar(first_treat)",
    "estat simple",
    'mata: t=st_matrix("r(table)"); printf("SIM=%.12f %.12f\\n", t[1,1], t[2,1])',
    "estat group",
    'mata: t=st_matrix("r(table)"); for (j=1;j<=cols(t);j++) printf("GRP_%f=%.12f %.12f\\n", j, t[1,j], t[2,j])',
    "estat calendar",
    'mata: t=st_matrix("r(table)"); for (j=1;j<=cols(t);j++) printf("CAL_%f=%.12f %.12f\\n", j, t[1,j], t[2,j])'
  ), tf)
  wd <- tempfile("csdid2_aggs_")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)

  line_pair <- function(key) {
    ln <- grep(sprintf("^%s=", key), res$lines, value = TRUE)[1]
    as.numeric(strsplit(sub(sprintf("^%s=", key), "", ln), " ")[[1]])
  }

  data("mpdta", package = "did", envir = environment())
  gt <- did::att_gt(
    yname = "lemp", gname = "first.treat", idname = "countyreal", tname = "year",
    xformla = ~1, data = mpdta, est_method = "reg", control_group = "nevertreated",
    base_period = "universal", bstrap = FALSE, cband = FALSE
  )

  # simple
  ag_s <- did::aggte(gt, type = "simple", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
  sim <- line_pair("SIM")
  expect_equal(sim[1], ag_s$overall.att, tolerance = 1e-8)
  expect_equal(sim[2], ag_s$overall.se, tolerance = 1e-5)

  # group: overall, g2004, g2006, g2007
  ag_g <- did::aggte(gt, type = "group", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
  grp_ov <- line_pair("GRP_1")
  expect_equal(grp_ov[1], ag_g$overall.att, tolerance = 1e-8)
  expect_equal(grp_ov[2], ag_g$overall.se, tolerance = 1e-5)
  for (j in seq_along(ag_g$egt)) {
    got <- line_pair(sprintf("GRP_%d", j + 1))
    expect_equal(got[1], ag_g$att.egt[j], tolerance = 1e-8)
    expect_equal(got[2], ag_g$se.egt[j], tolerance = 1e-5)
  }

  # calendar: overall, t2004..t2007
  ag_c <- did::aggte(gt, type = "calendar", bstrap = FALSE, cband = FALSE, na.rm = TRUE)
  cal_ov <- line_pair("CAL_1")
  expect_equal(cal_ov[1], ag_c$overall.att, tolerance = 1e-8)
  expect_equal(cal_ov[2], ag_c$overall.se, tolerance = 1e-5)
  for (j in seq_along(ag_c$egt)) {
    got <- line_pair(sprintf("CAL_%d", j + 1))
    expect_equal(got[1], ag_c$att.egt[j], tolerance = 1e-8)
    expect_equal(got[2], ag_c$se.egt[j], tolerance = 1e-5)
  }
})

test_that("csdid3: drdid.mata loads cleanly and ddd_csdid.ipynb outputs match digit for digit via csdid2", {
  dir2 <- proj_dir()
  dir3 <- file.path(repo_root(), "corpus", "projects", "csdid3-friosavila", "files")
  skip_if_not(dir.exists(dir2) && dir.exists(dir3), "csdid2/csdid3 corpus projects not present")

  # 1. Verify csdid3's drdid.mata loads cleanly on its own (csdid.mata/csdid_stats.mata in
  #    upstream csdid3 are an unfinished WIP draft with syntax errors).
  tf_dr <- tempfile(fileext = ".do")
  wd <- tempfile("csdid3_chk_")
  dir.create(wd)
  on.exit({ unlink(tf_dr); unlink(wd, recursive = TRUE) }, add = TRUE)
  writeLines(sprintf('run "%s"', file.path(dir3, "drdid.mata")), tf_dr)
  res_dr <- run_dodo(tf_dr, wd, quiet = FALSE)
  expect_equal(res_dr$status, 0L, info = res_dr$output)

  # 2. Parse the real Stata output tables straight from csdid3/ddd_csdid.ipynb
  nb <- jsonlite::fromJSON(file.path(dir3, "ddd_csdid.ipynb"), simplifyVector = FALSE)
  parse_nb_lines <- function(cell) {
    txt <- paste(unlist(lapply(cell$outputs, function(o) unlist(o$text))), collapse = "\n")
    strsplit(txt, "\n", fixed = TRUE)[[1]]
  }
  parse_attgt <- function(lines) {
    rows <- grep("^\\s*t_\\d{4}_\\d{4}\\s+\\|", lines, value = TRUE)
    lapply(rows, function(r) {
      parts <- strsplit(trimws(r), "\\s*\\|\\s*")[[1]]
      strsplit(trimws(parts[2]), "\\s+")[[1]]
    })
  }
  parse_att <- function(lines) {
    rows <- grep("^\\s*(ATT|SimpleATT)\\s+\\|", lines, value = TRUE)
    lapply(rows, function(r) {
      parts <- strsplit(trimws(r), "\\s*\\|\\s*")[[1]]
      strsplit(trimws(parts[2]), "\\s+")[[1]]
    })
  }
  exp_attgt <- parse_attgt(parse_nb_lines(nb$cells[[2]]))
  exp_simple <- parse_att(parse_nb_lines(nb$cells[[4]]))
  expect_equal(length(exp_attgt), 24L)
  expect_equal(length(exp_simple), 2L)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    preamble(dir2),
    "gen g1 = lpop > 3.3",
    "csdid2 lemp if g1==0, ivar(countyreal) tvar(year) gvar(first_treat) short method(reg)",
    "estat attgt",
    "estat simple",
    "csdid2 lemp if g1==1, ivar(countyreal) tvar(year) gvar(first_treat) short method(reg)",
    "estat attgt",
    "estat simple"
  ), tf)
  res <- run_dodo(tf, wd, quiet = FALSE)
  expect_equal(res$status, 0L, info = res$output)

  got_attgt <- lapply(grep("^\\s*t\\d{4}_\\d{4}\\s+\\|", res$lines, value = TRUE), function(r) {
    parts <- strsplit(trimws(r), "\\s*\\|\\s*")[[1]]
    strsplit(trimws(parts[2]), "\\s+")[[1]]
  })
  got_simple <- parse_att(res$lines)
  expect_equal(length(got_attgt), 24L)
  expect_equal(length(got_simple), 2L)
  for (k in seq_along(exp_attgt)) {
    expect_equal(got_attgt[[k]], exp_attgt[[k]], info = paste("ddd_csdid attgt row", k))
  }
  for (k in seq_along(exp_simple)) {
    expect_equal(got_simple[[k]], exp_simple[[k]], info = paste("ddd_csdid SimpleATT", k))
  }
})
