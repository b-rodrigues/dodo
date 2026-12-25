# Wave 25: fect_stata-xuyiqing, mvmeta-ucl (fixed + mm1), and dwlsmv test_acov (0/0 failures)

test_that("fect_stata-xuyiqing matches R TWFE imputation oracle on simdata1.dta", {
  fect_dir <- file.path(repo_root(), "corpus/projects/fect_stata-xuyiqing/files")
  skip_if_not(dir.exists(fect_dir))
  tmp <- tempfile("dodo-fect-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_fect.do")
  writeLines(c(
    sprintf('adopath + "%s"', fect_dir),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/reghdfe-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/ftools-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/stata-require-sergiocorreia/files/src")),
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/eyimfor-misconduct-synergies-replication/files/environment/ado_plus/_")),
    sprintf('use "%s", clear', file.path(fect_dir, "simdata1.dta")),
    'fect Y, treat(D) unit(id) time(time) method("fe") cov(X1 X2)',
    "matrix A = e(ATT)",
    "matrix C = e(coefs)",
    'display "FECT_ATT=" %12.8f A[1,1] " FECT_N=" %12.0f A[1,2]',
    'display "FECT_X1=" %12.8f C[1,2] " FECT_X2=" %12.8f C[1,3]'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  d <- haven::read_dta(file.path(fect_dir, "simdata1.dta"))
  d0 <- d[d$D == 0, ]
  d1 <- d[d$D == 1 & d$id %in% unique(d0$id) & d$time %in% unique(d0$time), ]
  m <- lm(Y ~ X1 + X2 + factor(id) + factor(time), data = d0)
  att_r <- mean(d1$Y - predict(m, newdata = d1))

  expect_equal(getn("FECT_N"), nrow(d1))
  expect_equal(getn("FECT_ATT"), att_r, tolerance = 1e-5)
  expect_equal(getn("FECT_X1"), unname(coef(m)["X1"]), tolerance = 1e-5)
  expect_equal(getn("FECT_X2"), unname(coef(m)["X2"]), tolerance = 1e-5)
})

test_that("mvmeta-ucl fixed and mm1 match R exact GLS and Jackson (2010) oracles", {
  mv_pkg <- file.path(repo_root(), "corpus/projects/mvmeta-ucl/files/package")
  mv_scr <- file.path(repo_root(), "corpus/projects/mvmeta-ucl/files/scripts")
  skip_if_not(dir.exists(mv_pkg))
  tmp <- tempfile("dodo-mvmeta-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_mvmeta.do")
  writeLines(c(
    sprintf('adopath + "%s"', mv_pkg),
    # 1. Berkey (1998) MM1
    sprintf('use "%s", clear', file.path(mv_pkg, "berkey.dta")),
    "mvmeta y V, mm1",
    "matrix B1 = e(b)",
    "matrix V1 = e(V)",
    "matrix S1 = e(Sigma)",
    'display "BK_B1=" %12.8f B1[1,1] " BK_B2=" %12.8f B1[1,2]',
    'display "BK_SE1=" %12.8f sqrt(V1[1,1]) " BK_SE2=" %12.8f sqrt(V1[2,2])',
    'display "BK_S11=" %12.8f S1[1,1] " BK_S12=" %12.8f S1[1,2] " BK_S22=" %12.8f S1[2,2]',
    # 2. Smoking fixed-effect GLS
    sprintf('use "%s", clear', file.path(mv_scr, "smoking_for_mvmeta.dta")),
    "mvmeta _y _S, fixed suppress(mm)",
    "matrix BF = e(b)",
    "matrix VF = e(V)",
    'display "SM_B1=" %12.8f BF[1,1] " SM_B2=" %12.8f BF[1,2] " SM_B3=" %12.8f BF[1,3]',
    'display "SM_SE1=" %12.8f sqrt(VF[1,1]) " SM_SE2=" %12.8f sqrt(VF[2,2]) " SM_SE3=" %12.8f sqrt(VF[3,3])'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  getn <- function(k) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", k), out))
    as.numeric(sub(sprintf("^%s=\\s*", k), "", m))
  }

  # Berkey MM1 exact oracle
  bk <- haven::read_dta(file.path(mv_pkg, "berkey.dta"))
  y1 <- bk$y1; y2 <- bk$y2; v1 <- bk$V11; v2 <- bk$V22; c12 <- bk$V12; n <- length(y1)
  mm1 <- function(ya, yb, va, vb, cab) {
    w <- 1 / sqrt(va * vb); W <- diag(w); X <- matrix(1, n, 1)
    Q <- sum(w * (ya - sum(w * ya) / sum(w)) * (yb - sum(w * yb) / sum(w)))
    V <- diag(sqrt(w)) %*% X
    A <- diag(n) - V %*% solve(t(V) %*% V) %*% t(V)
    (Q - sum(diag(A %*% diag(cab / sqrt(va * vb))))) / sum(diag(A %*% W))
  }
  S <- matrix(c(mm1(y1, y1, v1, v1, v1), mm1(y1, y2, v1, v2, c12),
                mm1(y2, y1, v2, v1, c12), mm1(y2, y2, v2, v2, v2)), 2, 2)
  Im <- matrix(0, 2, 2); ys <- c(0, 0)
  for (i in seq_len(n)) {
    Wi <- solve(matrix(c(v1[i], c12[i], c12[i], v2[i]), 2, 2) + S)
    Im <- Im + Wi; ys <- ys + as.numeric(Wi %*% c(y1[i], y2[i]))
  }
  Vr <- solve(Im); br <- as.numeric(Vr %*% ys)
  expect_equal(getn("BK_S11"), S[1, 1], tolerance = 1e-6)
  expect_equal(getn("BK_S12"), S[1, 2], tolerance = 1e-6)
  expect_equal(getn("BK_S22"), S[2, 2], tolerance = 1e-6)
  expect_equal(getn("BK_B1"), br[1], tolerance = 1e-6)
  expect_equal(getn("BK_B2"), br[2], tolerance = 1e-6)
  expect_equal(getn("BK_SE1"), sqrt(Vr[1, 1]), tolerance = 1e-6)
  expect_equal(getn("BK_SE2"), sqrt(Vr[2, 2]), tolerance = 1e-6)

  # Smoking fixed-effect GLS exact oracle
  sm <- haven::read_dta(file.path(mv_scr, "smoking_for_mvmeta.dta"))
  Im <- matrix(0, 3, 3); ys <- rep(0, 3)
  for (i in seq_len(nrow(sm))) {
    y <- c(sm[["_y_B"]][i], sm[["_y_C"]][i], sm[["_y_D"]][i])
    Sm <- matrix(c(sm[["_S_B_B"]][i], sm[["_S_B_C"]][i], sm[["_S_B_D"]][i],
                   sm[["_S_B_C"]][i], sm[["_S_C_C"]][i], sm[["_S_C_D"]][i],
                   sm[["_S_B_D"]][i], sm[["_S_C_D"]][i], sm[["_S_D_D"]][i]), 3, 3)
    obs <- which(!is.na(y))
    if (length(obs) == 0) next
    Wi <- solve(Sm[obs, obs, drop = FALSE])
    Im[obs, obs] <- Im[obs, obs] + Wi
    ys[obs] <- ys[obs] + as.numeric(Wi %*% y[obs])
  }
  Vf <- solve(Im); bf <- as.numeric(Vf %*% ys)
  expect_equal(getn("SM_B1"), bf[1], tolerance = 1e-6)
  expect_equal(getn("SM_B2"), bf[2], tolerance = 1e-6)
  expect_equal(getn("SM_B3"), bf[3], tolerance = 1e-6)
  expect_equal(getn("SM_SE1"), sqrt(Vf[1, 1]), tolerance = 1e-6)
  expect_equal(getn("SM_SE2"), sqrt(Vf[2, 2]), tolerance = 1e-6)
  expect_equal(getn("SM_SE3"), sqrt(Vf[3, 3]), tolerance = 1e-6)
})

test_that("bbachilles-dwlsmv test_acov passes both numeric and error-path checks", {
  dwl <- file.path(repo_root(), "corpus/projects/bbachilles-dwlsmv/files")
  skip_if_not(dir.exists(dwl))
  tmp <- tempfile("dodo-acov-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_acov.do")
  writeLines(c(
    sprintf('cd "%s"', dwl),
    sprintf('adopath + "%s"', file.path(dwl, "dist")),
    "do tests/unit/test_acov.do"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L)
  expect_true(grepl("test_acov: 0 failure\\(s\\)", paste(res$output, collapse = "\n")))
})
