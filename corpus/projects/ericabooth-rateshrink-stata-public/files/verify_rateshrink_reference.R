# verify_rateshrink_reference.R: reference values for verify_rateshrink.do
#
# Usage:
#   Rscript verify_rateshrink_reference.R <materials folder> <output folder> [R library]
#
# <materials folder> is a clone of
# https://github.com/ericabooth/BetaBinomialPaperMaterials (the R code and
# example data of Field, Malone, Dong, Booth, and Hastings 2026). The script
# needs the R packages VGAM and readxl; the optional third argument adds a
# library folder to the search path.
#
# For each data set and measure it writes two sets of numbers:
#   ml_*   the paper's own method: the Beta prior fit by maximum likelihood
#          with VGAM::vglm(betabinomial), exactly as in beta_rel_method.R and
#          beta_rel_threshold_tool.R, then reliability n/(n + alpha + beta),
#          the Adams (2009) reliability, pbeta(threshold, y + a, n - y + b),
#          the 95% posterior interval, and the log likelihood
#   nb_*   the Poisson-gamma prior fit by maximum likelihood of the negative
#          binomial with the denominator as exposure (for type(ebgamma)
#          method(ml)), with nlm() on R's dnbinom()
#   mom_*  the same quantities at the method-of-moments prior that rateshrink
#          documents in its help file, coded here independently of the .ado,
#          plus the shrunken rate and the 95% posterior interval (qbeta)
# Output: verify_reference_units.csv (one row per unit) and
#         verify_reference_params.csv (one row per data set and measure).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript verify_rateshrink_reference.R <materials> <outdir> [Rlib]")
mat <- args[1]
out <- args[2]
if (length(args) >= 3 && nzchar(args[3])) .libPaths(c(args[3], .libPaths()))
for (p in c("VGAM", "readxl")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("R package ", p, " is required; install.packages(\"", p, "\")")
}
suppressMessages({ library(VGAM); library(readxl) })

# the paper's fit, copied from beta_rel_method.R
ml_prior <- function(y, n) {
  fit <- vglm(cbind(y, n - y) ~ 1, betabinomial)
  mu <- exp(coef(fit, matrix = TRUE)[1]) / (1 + exp(coef(fit, matrix = TRUE)[1]))
  gamma <- exp(coef(fit, matrix = TRUE)[2]) / (1 + exp(coef(fit, matrix = TRUE)[2]))
  theta <- gamma / (1 - gamma)
  c(alpha = unname(mu / theta), beta = unname((1 - mu) / theta))
}

# full beta-binomial log likelihood at (alpha, beta), from VGAM's density
bb_ll <- function(a, b, y, n) sum(dbetabinom.ab(y, n, a, b, log = TRUE))

# negative binomial (Poisson-gamma marginal) fit for type(ebgamma): prior
# Gamma(alpha, rate beta) on the rate, counts y with exposure E, so
# y ~ NB(size = alpha, mean = E*alpha/beta); fit with nlm() on the log scale
# using R's own dnbinom(), an implementation independent of the .ado
nb_ll <- function(a, b, y, E) sum(dnbinom(y, size = a, mu = E * a / b, log = TRUE))
nb_fit <- function(y, E) {
  f <- function(p) -nb_ll(exp(p[1]), exp(p[2]), y, E)
  r <- mean(y) / mean(E)
  fit <- nlm(f, c(0, -log(r)), gradtol = 1e-12, steptol = 1e-14, iterlim = 1000)
  fit <- nlm(f, fit$estimate, gradtol = 1e-12, steptol = 1e-14, iterlim = 1000)
  c(alpha = exp(fit$estimate[1]), beta = exp(fit$estimate[2]))
}

# the rateshrink help file's method of moments (type(ebbeta))
mom_prior <- function(y, n) {
  p <- y / n
  pbar <- mean(p)
  s2 <- var(p)
  tau2 <- s2 - mean(pbar * (1 - pbar) / n)
  tau2 <- max(tau2, 1e-6 * pbar * (1 - pbar))
  M <- pbar * (1 - pbar) / tau2 - 1
  if (M <= 0) return(c(alpha = 1, beta = 1))
  c(alpha = M * pbar, beta = M * (1 - pbar))
}

adams <- function(a, b, y, n) {
  vt <- a * b / ((a + b)^2 * (a + b + 1))
  vt / (vt + (y / n) * (1 - y / n) / n)
}

specs <- list(
  list(key = "example",   file = "Example data.xlsx",               y = "yes",         n = "total", thr = 0.35),
  list(key = "fig_mm",    file = "Figure test data.xlsx",           y = "yes_mostmod", n = "total", thr = 0.35),
  list(key = "fig_larc",  file = "Figure test data.xlsx",           y = "yes_larc",    n = "total", thr = 0.05),
  list(key = "orig_mm",   file = "orig data/Orig sample data.xlsx", y = "yes_mostmod", n = "total", thr = 0.35),
  list(key = "orig_larc", file = "orig data/Orig sample data.xlsx", y = "yes_larc",    n = "total", thr = 0.05)
)

units <- list()
params <- list()
for (s in specs) {
  d <- as.data.frame(read_excel(file.path(mat, s$file)))
  y <- d[[s$y]]
  n <- d[[s$n]]
  id <- d$ClinicID
  keep <- n > 0                      # as the paper's code does
  y <- y[keep]; n <- n[keep]; id <- id[keep]
  ml <- ml_prior(y, n)
  mm <- mom_prior(y, n)
  nb <- nb_fit(y, n)
  G <- nb[["alpha"]]; H <- nb[["beta"]]
  a <- mm[["alpha"]]; b <- mm[["beta"]]
  A <- ml[["alpha"]]; B <- ml[["beta"]]
  units[[s$key]] <- data.frame(
    key = s$key, row = which(keep), id = id, y = y, n = n,
    mom_shr = (y + a) / (n + a + b),
    mom_lb = qbeta(0.025, y + a, n - y + b),
    mom_ub = qbeta(0.975, y + a, n - y + b),
    mom_rel = n / (n + a + b),
    mom_adams = adams(a, b, y, n),
    mom_pbelow = pbeta(s$thr, y + a, n - y + b),
    ml_shr = (y + A) / (n + A + B),
    ml_rel = n / (n + A + B),
    ml_adams = adams(A, B, y, n),
    ml_pbelow = pbeta(s$thr, y + A, n - y + B),
    ml_lb = qbeta(0.025, y + A, n - y + B),
    ml_ub = qbeta(0.975, y + A, n - y + B),
    nb_shr = (y + G) / (n + H),
    nb_lb = qgamma(0.025, y + G, rate = n + H),
    nb_ub = qgamma(0.975, y + G, rate = n + H)
  )
  params[[s$key]] <- data.frame(
    key = s$key, file = s$file, ycol = s$y, thr = s$thr, N = length(y),
    a_mom = a, b_mom = b, a_ml = A, b_ml = B,
    minn_mom = ceiling((a + b) * 0.7 / 0.3 - 1e-9),
    minn_ml = ceiling((A + B) * 0.7 / 0.3 - 1e-9),
    ll_ml = bb_ll(A, B, y, n),
    a_nb = G, b_nb = H, ll_nb = nb_ll(G, H, y, n)
  )
}
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, units), file.path(out, "verify_reference_units.csv"), row.names = FALSE)
pp <- do.call(rbind, params)
write.csv(pp, file.path(out, "verify_reference_params.csv"), row.names = FALSE)
options(width = 150)
print(pp, digits = 8)
cat("R", R.version$major, ".", R.version$minor, "; VGAM", as.character(packageVersion("VGAM")), "\n")
