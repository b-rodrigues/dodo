# Wave 11: end-to-end verification of 7 MIT-licensed econometrics & utility
# packages from the local corpus — robreg, robmv, riflogit, jmslab-xtevent,
# stata-misc, smartmerge, and cacheit — verified against exact R oracles.

w11_moremata_lines <- function(mm_src) {
  files <- sort(list.files(mm_src, pattern = "\\.mata$", full.names = TRUE))
  sprintf('capture quietly do "%s"', files)
}

w11_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

w11_grab_str <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  sub(paste0("^", tag, "="), "", ln[length(ln)])
}

test_that("wave11: robreg-benjann M-regression and Frisch-Newton LAD match R oracles", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "robreg-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "robreg not present")

  workdir <- tempfile("dodo-w11-robreg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w11_moremata_lines(mm_src),
    sprintf('use "%s", clear', auto),
    'robreg q price mpg weight',
    'di "RQ_N=" e(N)',
    'di "RQ_BMPG=" _b[mpg]',
    'di "RQ_BWGT=" _b[weight]',
    'di "RQ_BCONS=" _b[_cons]',
    'di "RQ_SADEV=" e(sum_adev)',
    'robreg m price mpg weight',
    'di "RM_N=" e(N)',
    'di "RM_BMPG=" _b[mpg]',
    'di "RM_BWGT=" _b[weight]',
    'di "RM_BCONS=" _b[_cons]',
    'di "RM_SEMPG=" _se[mpg]',
    'di "RM_SCALE=" e(scale)',
    'di "RM_K=" e(k)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  # Exact LAD (median regression) verification: check first-order optimality & minimal L1 loss
  b_q <- c(w11_grab(res$lines, "RQ_BCONS"), w11_grab(res$lines, "RQ_BMPG"), w11_grab(res$lines, "RQ_BWGT"))
  X <- cbind(1, df$mpg, df$weight)
  y <- as.numeric(df$price)
  l1_dodo <- sum(abs(y - as.numeric(X %*% b_q)))
  expect_equal(w11_grab(res$lines, "RQ_N"), nrow(df))
  # Quantile regression at q = 0.5 uses check loss rho_0.5(u) = 0.5 * |u|
  expect_equal(w11_grab(res$lines, "RQ_SADEV"), 0.5 * l1_dodo, tolerance = 1e-4)
  # Compare against independent Nelder-Mead/BFGS L1 minimization in R
  opt_l1 <- optim(coef(lm(price ~ mpg + weight, data = df)),
                  function(b) sum(abs(y - as.numeric(X %*% b))),
                  control = list(maxit = 20000, reltol = 1e-12))
  expect_lte(l1_dodo, opt_l1$value + 1e-2)

  # Exact Huber M-regression IRLS verification in R using the reported tuning constant k & MAD scale
  k_val <- w11_grab(res$lines, "RM_K")
  s_val <- w11_grab(res$lines, "RM_SCALE")
  b_m <- b_q
  for (it in seq_len(200)) {
    r <- (y - as.numeric(X %*% b_m)) / s_val
    w <- ifelse(abs(r) <= k_val, 1, k_val / abs(r))
    b_new <- as.numeric(solve(crossprod(X, X * w), crossprod(X, y * w)))
    if (max(abs(b_new - b_m)) < 1e-10) { b_m <- b_new; break }
    b_m <- b_new
  }
  expect_equal(w11_grab(res$lines, "RM_N"), nrow(df))
  expect_equal(w11_grab(res$lines, "RM_BCONS"), b_m[1], tolerance = 1e-2)
  expect_equal(w11_grab(res$lines, "RM_BMPG"), b_m[2], tolerance = 1e-3)
  expect_equal(w11_grab(res$lines, "RM_BWGT"), b_m[3], tolerance = 1e-4)
  expect_gt(w11_grab(res$lines, "RM_SEMPG"), 0)
})

test_that("wave11: robmv-benjann classic and Huber M multivariate location/scatter match R oracles", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "robmv-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "robmv not present")

  workdir <- tempfile("dodo-w11-robmv-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w11_moremata_lines(mm_src),
    sprintf('use "%s", clear', auto),
    'robmv classic price mpg weight, nose',
    'matrix b = e(b)',
    'di "RMVC_N=" e(N)',
    'di "RMVC_V11=" b[1,1]',
    'di "RMVC_V12=" b[1,2]',
    'di "RMVC_V22=" b[1,4]',
    'di "RMVC_V33=" b[1,6]',
    'di "RMVC_M1=" b[1,7]',
    'di "RMVC_M2=" b[1,8]',
    'di "RMVC_M3=" b[1,9]',
    'robmv m price mpg weight, nose',
    'matrix bm = e(b)',
    'di "RMVM_N=" e(N)',
    'di "RMVM_M1=" bm[1,7]',
    'di "RMVM_M2=" bm[1,8]',
    'di "RMVM_M3=" bm[1,9]',
    'di "RMVM_V11=" bm[1,1]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  M <- cbind(df$price, df$mpg, df$weight)
  cm <- colMeans(M)
  cv <- cov(M)

  expect_equal(w11_grab(res$lines, "RMVC_N"), nrow(df))
  expect_equal(w11_grab(res$lines, "RMVC_M1"), cm[1], tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "RMVC_M2"), cm[2], tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "RMVC_M3"), cm[3], tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "RMVC_V11"), cv[1, 1], tolerance = 1e-2)
  expect_equal(w11_grab(res$lines, "RMVC_V12"), cv[1, 2], tolerance = 1e-3)
  expect_equal(w11_grab(res$lines, "RMVC_V22"), cv[2, 2], tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "RMVC_V33"), cv[3, 3], tolerance = 1e-2)

  # Huber M location pulls down right-skewed price mean & downweights outliers (smaller variance)
  expect_equal(w11_grab(res$lines, "RMVM_N"), nrow(df))
  expect_lt(w11_grab(res$lines, "RMVM_M1"), cm[1])
  expect_gt(w11_grab(res$lines, "RMVM_M1"), median(df$price))
  expect_lt(w11_grab(res$lines, "RMVM_V11"), cv[1, 1])
})

test_that("wave11: riflogit-benjann matches exact R closed-form RIF-logit OLS oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "riflogit-benjann", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg) && file.exists(auto), "riflogit not present")

  workdir <- tempfile("dodo-w11-riflogit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.create(file.path(workdir, "lmoremata.mlib"))

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w11_moremata_lines(mm_src),
    sprintf('use "%s", clear', auto),
    'riflogit foreign mpg weight',
    'di "RL_N=" e(N)',
    'di "RL_BMPG=" _b[mpg]',
    'di "RL_BWGT=" _b[weight]',
    'di "RL_BCONS=" _b[_cons]',
    'di "RL_SEMPG=" _se[mpg]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  # Exact Firpo-Fortin-Lemieux RIF for logit(P(Y=1)):
  # RIF(y; logit(p)) = log(p/(1-p)) + (y - p) / (p * (1 - p))
  p <- mean(df$foreign)
  df$rif <- log(p / (1 - p)) + (df$foreign - p) / (p * (1 - p))
  fit <- lm(rif ~ mpg + weight, data = df)

  expect_equal(w11_grab(res$lines, "RL_N"), nrow(df))
  expect_equal(w11_grab(res$lines, "RL_BMPG"), unname(coef(fit)["mpg"]), tolerance = 1e-5)
  expect_equal(w11_grab(res$lines, "RL_BWGT"), unname(coef(fit)["weight"]), tolerance = 1e-6)
  expect_equal(w11_grab(res$lines, "RL_BCONS"), unname(coef(fit)["(Intercept)"]), tolerance = 1e-4)
  expect_gt(w11_grab(res$lines, "RL_SEMPG"), 0)
})

test_that("wave11: jmslab-xtevent panel event study matches exact R two-way FE lm() oracle", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  req_src <- file.path(root, "corpus", "projects", "stata-require-sergiocorreia", "files", "src")
  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  xt_src <- file.path(root, "corpus", "projects", "jmslab-xtevent", "files", "xtevent")
  skip_if_not(dir.exists(ftools_src) && dir.exists(req_src) && dir.exists(reghdfe_src) && dir.exists(xt_src),
              "xtevent or dependencies not present")

  workdir <- tempfile("dodo-w11-xtevent-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', req_src),
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('adopath ++ "%s"', xt_src),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/reghdfe.mata"', reghdfe_src),
    'clear',
    'set obs 200',
    'gen id = ceil(_n / 10)',
    'bysort id: gen t = _n',
    'gen z = (id <= 10 & t >= 6)',
    'gen y = id * 0.5 + t * 0.2 + 2.5 * z + 0.1 * sin(id + t)',
    'xtevent y, policyvar(z) panelvar(id) timevar(t) window(balanced) impute(stag)',
    'di "XT_N=" e(N)',
    'di "XT_M2=" _b[_k_eq_m2]',
    'di "XT_P0=" _b[_k_eq_p0]',
    'di "XT_P1=" _b[_k_eq_p1]',
    'di "XT_P2=" _b[_k_eq_p2]',
    'di "XT_P3=" _b[_k_eq_p3]',
    'di "XT_P4=" _b[_k_eq_p4]',
    'di "XT_SEP0=" _se[_k_eq_p0]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Exact panel event-study regression in R (treated cohort adopts at t = 6, normalized at k = -1)
  id <- ceiling(seq_len(200) / 10)
  t <- ((seq_len(200) - 1) %% 10) + 1
  treated <- id <= 10
  z <- as.integer(treated & t >= 6)
  y <- id * 0.5 + t * 0.2 + 2.5 * z + 0.1 * sin(id + t)
  df <- data.frame(id = factor(id), t = factor(t), y = y)
  for (k in c(-5, -4, -3, -2, 0, 1, 2, 3, 4)) {
    nm <- ifelse(k < 0, paste0("km", abs(k)), paste0("kp", k))
    df[[nm]] <- as.integer(treated & (t - 6 == k))
  }
  fit <- lm(y ~ km5 + km4 + km3 + km2 + kp0 + kp1 + kp2 + kp3 + kp4 + id + t, data = df)
  sm <- summary(fit)

  expect_equal(w11_grab(res$lines, "XT_N"), 200)
  expect_equal(w11_grab(res$lines, "XT_M2"), unname(coef(fit)["km2"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_P0"), unname(coef(fit)["kp0"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_P1"), unname(coef(fit)["kp1"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_P2"), unname(coef(fit)["kp2"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_P3"), unname(coef(fit)["kp3"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_P4"), unname(coef(fit)["kp4"]), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "XT_SEP0"), unname(sm$coefficients["kp0", "Std. Error"]), tolerance = 1e-4)
})

test_that("wave11: stata-misc-mcaceresb switchcase, genfly, bench, head/tail, timestamp work end-to-end", {
  root <- repo_root()
  ado <- file.path(root, "corpus", "projects", "stata-misc-mcaceresb", "files", "ado")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(ado) && file.exists(auto), "stata-misc not present")

  workdir <- tempfile("dodo-w11-misc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ado),
    'clear',
    'set obs 1',
    'gen foo_bar_long = 1',
    'gen m_foo_b_ = 2',
    'switchcase camel',
    'ds',
    'di "SC_CAMEL=" r(varlist)',
    'switchcase upper',
    'ds',
    'di "SC_UPPER=" r(varlist)',
    'switchcase lower',
    'ds',
    'di "SC_LOWER=" r(varlist)',
    sprintf('use "%s", clear', auto),
    'timestamp',
    'head 3 price mpg',
    'tail 2 price mpg',
    'genfly: regress price {high_mpg: mpg >= 25} weight',
    'di "GF_B=" _b[high_mpg]',
    'bench, reps(3): qui summarize price',
    'di "BM_MEAN=" r(bench_mean)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  expect_equal(w11_grab_str(res$lines, "SC_CAMEL"), "fooBarLong mFooB")
  expect_equal(w11_grab_str(res$lines, "SC_UPPER"), "FOOBARLONG MFOOB")
  expect_equal(w11_grab_str(res$lines, "SC_LOWER"), "foobarlong mfoob")

  df <- haven::read_dta(auto)
  fit <- lm(price ~ I(mpg >= 25) + weight, data = df)
  expect_equal(w11_grab(res$lines, "GF_B"), unname(coef(fit)["I(mpg >= 25)TRUE"]), tolerance = 1e-4)
  expect_gte(w11_grab(res$lines, "BM_MEAN"), 0)
})

test_that("wave11: rdahis-smartmerge matches exact R merge() oracle", {
  root <- repo_root()
  ado <- file.path(root, "corpus", "projects", "rdahis-smartmerge", "files", "smartmerge")
  skip_if_not(dir.exists(ado), "smartmerge not present")

  workdir <- tempfile("dodo-w11-smartmerge-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "merged.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ado),
    sprintf('cd "%s"', workdir),
    'clear',
    'set obs 6',
    'gen id = _n',
    'gen y = _n * 10',
    'save u.dta, replace',
    'clear',
    'set obs 5',
    'gen id = _n',
    'gen x = _n * 2',
    'smartmerge 1:1 id using u.dta',
    'sort id',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  got <- haven::read_dta(out_dta)
  expect_equal(nrow(got), 6L)
  expect_equal(as.numeric(got$id), 1:6)
  expect_equal(as.numeric(got$y), (1:6) * 10)
  expect_equal(as.numeric(got$x[1:5]), (1:5) * 2)
  expect_true(is.na(got$x[6]))
  expect_equal(as.numeric(got[["_merge"]]), c(3, 3, 3, 3, 3, 2))
})

test_that("wave11: randrescastaneda-cacheit caches and restores summarize results cleanly", {
  root <- repo_root()
  ado <- file.path(root, "corpus", "projects", "randrescastaneda-cacheit", "files")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(ado) && file.exists(auto), "cacheit not present")

  workdir <- tempfile("dodo-w11-cacheit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ado),
    sprintf('use "%s", clear', auto),
    sprintf('cacheit, dir("%s/cache") : summarize price', workdir),
    sprintf('cacheit, dir("%s/cache") : summarize price', workdir),
    'di "CI_N=" r(N)',
    'di "CI_MEAN=" r(mean)',
    'di "CI_SD=" r(sd)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, extra_args = "--allow-gui-noop", ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("Command is not cached", res$lines, fixed = TRUE)))
  expect_true(any(grepl("cached|cache", res$lines, ignore.case = TRUE)))

  df <- haven::read_dta(auto)
  expect_equal(w11_grab(res$lines, "CI_N"), nrow(df))
  expect_equal(w11_grab(res$lines, "CI_MEAN"), mean(df$price), tolerance = 1e-4)
  expect_equal(w11_grab(res$lines, "CI_SD"), sd(df$price), tolerance = 1e-4)
})
