test_that("cobanomics-rbiprobit matches exact R bivariate probit MLE on ess7_uk.dta", {
  root <- repo_root()
  rb_dir <- file.path(root, "corpus", "projects", "cobanomics-rbiprobit", "files")
  dta <- file.path(rb_dir, "data", "ess7_uk.dta")
  skip_if_not(dir.exists(file.path(rb_dir, "ado")) && file.exists(dta))

  df <- haven::read_dta(dta)
  y1 <- as.numeric(df$redist)
  y2 <- as.numeric(df$pareduc)
  age <- as.numeric(df$age)
  fem <- as.numeric(df$female)
  urb <- as.numeric(df$urban)
  ok <- is.finite(y1) & is.finite(y2) & is.finite(age) & is.finite(fem) & is.finite(urb)
  y1 <- y1[ok]; y2 <- y2[ok]; age <- age[ok]; fem <- fem[ok]; urb <- urb[ok]

  # Exact bivariate normal CDF via t = sin(theta) substitution (cancels 1/sqrt(1-t^2)):
  # P(X <= h, Y <= k) = Phi(h)*Phi(k) + (1/(2*pi)) * integral_0^{asin(r)} exp(-(h^2-2*sin(th)*h*k+k^2)/(2*cos(th)^2)) d(th)
  bvn_cdf <- function(h, k, r) {
    base <- pnorm(h) * pnorm(k)
    if (all(abs(r) < 1e-12)) return(base)
    th_max <- asin(r)
    nodes <- c(0.013046735741414139, 0.06746831665550774, 0.1602952158504878,
               0.2833023029353764, 0.4255628305091844, 0.5744371694908156,
               0.7166976970646236, 0.8397047841495122, 0.9325316833444923,
               0.9869532642585859)
    wts <- c(0.03333567215434407, 0.0747256745752903, 0.10954318125799102,
             0.13463335965499817, 0.14776211235737643, 0.14776211235737643,
             0.13463335965499817, 0.10954318125799102, 0.0747256745752903,
             0.03333567215434407)
    acc <- numeric(length(h))
    for (m in seq_along(nodes)) {
      th <- th_max * nodes[m]
      ct <- cos(th)
      st <- sin(th)
      acc <- acc + wts[m] * exp(-(h^2 - 2 * st * h * k + k^2) / (2 * ct * ct))
    }
    pmin(pmax(base + th_max * acc / (2 * pi), 1e-300), 1)
  }

  q1 <- 2 * y1 - 1
  q2 <- 2 * y2 - 1
  nll <- function(par) {
    xb <- par[1] * y2 + par[2] * age + par[3] * fem + par[4] * urb + par[5]
    zg <- par[6] * age + par[7] * fem + par[8] * urb + par[9]
    rho <- tanh(par[10])
    -sum(log(bvn_cdf(q1 * xb, q2 * zg, q1 * q2 * rho)))
  }
  p1 <- glm(y1 ~ y2 + age + fem + urb, family = binomial(link = "probit"))
  p2 <- glm(y2 ~ age + fem + urb, family = binomial(link = "probit"))
  start <- c(
    coef(p1)["y2"], coef(p1)["age"], coef(p1)["fem"], coef(p1)["urb"], coef(p1)["(Intercept)"],
    coef(p2)["age"], coef(p2)["fem"], coef(p2)["urb"], coef(p2)["(Intercept)"],
    0
  )
  fit <- optim(
    start, nll, method = "BFGS",
    control = list(
      reltol = 1e-14, maxit = 1000,
      parscale = c(0.5, 0.01, 0.1, 0.1, 0.5, 0.01, 0.1, 0.1, 0.5, 0.5)
    )
  )
  r_ll <- -fit$value

  tmp <- tempfile("dodo-rbiprobit-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "test_rb.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(rb_dir, "ado")),
    sprintf('use "%s", clear', dta),
    "rbiprobit redist = age female urban, endog(pareduc = age female urban)",
    "display \"RB_N=\" e(N)",
    "display \"RB_LL=\" %16.8f e(ll)",
    "display \"RB_END=\" %16.8f _b[redist:1.pareduc]",
    "display \"RB_AGE1=\" %16.8f _b[redist:age]",
    "display \"RB_ARHO=\" %16.8f _b[/atanrho]",
    "display \"RB_RHO=\" %16.8f e(rho)"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(grab("RB_N"), length(y1))
  expect_equal(grab("RB_LL"), r_ll, tolerance = 1e-5)
  expect_equal(grab("RB_END"), unname(fit$par[1]), tolerance = 1e-4)
  expect_equal(grab("RB_AGE1"), unname(fit$par[2]), tolerance = 1e-4)
  expect_equal(grab("RB_ARHO"), unname(fit$par[10]), tolerance = 1e-4)
  expect_equal(grab("RB_RHO"), tanh(unname(fit$par[10])), tolerance = 1e-4)
})

test_that("xtevent-jmslab OLS event study matches exact R TWFE lm() oracle", {
  root <- repo_root()
  xt_dir <- file.path(root, "corpus", "projects", "xtevent-jmslab", "files")
  dta <- file.path(xt_dir, "test", "example31.dta")
  skip_if_not(dir.exists(file.path(xt_dir, "xtevent")) && file.exists(dta))

  tmp <- tempfile("dodo-xtevent-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "test_xtevent.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(xt_dir, "xtevent")),
    sprintf('use "%s", clear', dta),
    "xtevent y eta, panelvar(i) timevar(t) policyvar(z) window(5)",
    "display \"XE_N=\" e(N)",
    "display \"XE_M6=\" %16.8f _b[_k_eq_m6]",
    "display \"XE_M2=\" %16.8f _b[_k_eq_m2]",
    "display \"XE_P0=\" %16.8f _b[_k_eq_p0]",
    "display \"XE_P3=\" %16.8f _b[_k_eq_p3]",
    "display \"XE_P6=\" %16.8f _b[_k_eq_p6]",
    "display \"XE_ETA=\" %16.8f _b[eta]",
    "save \"xte_out.dta\", replace"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  # Build exact event-time indicators independently in R from example31.dta (i, t, z).
  raw <- haven::read_dta(dta)
  d0 <- as.data.frame(raw)
  d0 <- d0[order(d0$i, d0$t), ]
  # Compute policy change dz_it = z_it - z_{i,t-1} (within panel) and endpoint bins [-6, +6]
  z_mat <- split(d0$z, d0$i)
  t_mat <- split(d0$t, d0$i)
  ev_vars <- c("_k_eq_m6", "_k_eq_m5", "_k_eq_m4", "_k_eq_m3", "_k_eq_m2",
               "_k_eq_p0", "_k_eq_p1", "_k_eq_p2", "_k_eq_p3", "_k_eq_p4",
               "_k_eq_p5", "_k_eq_p6")
  ev_mat <- matrix(0, nrow = nrow(d0), ncol = length(ev_vars))
  colnames(ev_mat) <- ev_vars
  row_pos <- 1L
  for (nm in names(z_mat)) {
    zi <- z_mat[[nm]]
    ni <- length(zi)
    # Event time k = t - t_event (find first period with z == 1)
    dz <- c(0, diff(zi))
    ev_idx <- which(dz != 0)
    # In example31.dta each treated unit has a single step change at ev_idx;
    # k = t - t_event; bin <= -6 into _k_eq_m6 and >= 6 into _k_eq_p6; -1 omitted.
    if (length(ev_idx) == 1L) {
      ks <- seq_len(ni) - ev_idx
      ks_bin <- pmin(pmax(ks, -6L), 6L)
      for (r in seq_len(ni)) {
        k <- ks_bin[r]
        if (k == -1L) next
        cname <- if (k < 0L) paste0("_k_eq_m", abs(k)) else paste0("_k_eq_p", k)
        ev_mat[row_pos + r - 1L, cname] <- 1
      }
    } else if (length(ev_idx) > 1L) {
      # General cumulative Freyaldenhoven-Hansen-Shapiro-Perez representation
      for (r in seq_len(ni)) {
        for (ei in ev_idx) {
          k <- r - ei
          if (k == -1L) next
          if (k >= -5L && k <= 5L) {
            cname <- if (k < 0L) paste0("_k_eq_m", abs(k)) else paste0("_k_eq_p", k)
            ev_mat[row_pos + r - 1L, cname] <- ev_mat[row_pos + r - 1L, cname] + dz[ei]
          }
        }
        # Endpoints: z_{i,t-6} (for +6) and 1 - z_{i,t+5} (for -6)
        if (r - 6L >= 1L) ev_mat[row_pos + r - 1L, "_k_eq_p6"] <- zi[r - 6L]
        if (r + 5L <= ni) ev_mat[row_pos + r - 1L, "_k_eq_m6"] <- 1 - zi[r + 5L]
      }
    }
    row_pos <- row_pos + ni
  }
  d <- cbind(d0, as.data.frame(ev_mat))
  # xtevent with window(5) keeps observations where endpoint lags/leads exist (t in 7..15).
  d <- d[d$t >= 7 & d$t <= 15, ]
  cols <- c("y", ev_vars, "eta")
  d$t_fac <- factor(d$t)
  mm_t <- model.matrix(~ t_fac, data = d)[, -1, drop = FALSE]
  mat <- as.matrix(cbind(d[, cols], mm_t))
  g <- factor(d$i)
  mat_dm <- mat - apply(mat, 2, function(col) ave(col, g, FUN = mean))
  fit_r <- lm.fit(mat_dm[, -1], mat_dm[, 1])
  r_b <- fit_r$coefficients

  expect_equal(grab("XE_N"), nrow(d))
  expect_equal(grab("XE_M6"), unname(r_b["_k_eq_m6"]), tolerance = 1e-4)
  expect_equal(grab("XE_M2"), unname(r_b["_k_eq_m2"]), tolerance = 1e-4)
  expect_equal(grab("XE_P0"), unname(r_b["_k_eq_p0"]), tolerance = 1e-4)
  expect_equal(grab("XE_P3"), unname(r_b["_k_eq_p3"]), tolerance = 1e-4)
  expect_equal(grab("XE_P6"), unname(r_b["_k_eq_p6"]), tolerance = 1e-4)
  expect_equal(grab("XE_ETA"), unname(r_b["eta"]), tolerance = 1e-4)
})
