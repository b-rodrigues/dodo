# Stata 19 Finite Mixture Models Reference Manual — fmm: intreg
# https://www.stata.com/manuals/fmmfmmintreg.pdf
#
# 2-component interval regression covering point [a,a], interval [a,b],
# left-censored [.,b], right-censored [a,.], and missing [.,.] rows.

test_that("FMM manual 006 fmm: intreg matches verified R MLE oracle", {
  set.seed(1906)
  n <- 300L
  x <- rnorm(n)
  off <- rnorm(n, 0, 0.2)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  ystar <- ifelse(cls == 1L, 0.5 + 0.8 * x + off + rnorm(n, 0, 0.7),
                  4.5 + 1.2 * x + off + rnorm(n, 0, 0.8))
  yl <- ystar; yu <- ystar
  kind <- sample(c("pt", "int", "left", "right"), n, replace = TRUE, prob = c(0.4, 0.3, 0.15, 0.15))
  yl[kind == "int"] <- floor(ystar[kind == "int"])
  yu[kind == "int"] <- yl[kind == "int"] + 1
  yl[kind == "left"] <- NA_real_
  yu[kind == "left"] <- ceiling(ystar[kind == "left"])
  yl[kind == "right"] <- floor(ystar[kind == "right"])
  yu[kind == "right"] <- NA_real_
  # Add 5 completely missing rows that must be excluded
  yl[1:5] <- NA_real_; yu[1:5] <- NA_real_
  df <- data.frame(yl = yl, yu = yu, x = x, off = off)

  keep <- !(is.na(yl) & is.na(yu))
  X <- model.matrix(~ x, data = df[keep, ])
  yl_k <- ifelse(is.na(yl[keep]), -Inf, yl[keep])
  yu_k <- ifelse(is.na(yu[keep]), Inf, yu[keep])
  o <- fmm_r_mle(
    list(list(family = "intreg", y = yl_k, y2 = yu_k, X = X, offset = off[keep]),
         list(family = "intreg", y = yl_k, y2 = yu_k, X = X, offset = off[keep])),
    starts = list(c(0.2, 0.5, 0.8, log(0.7), 4.5, 1.2, log(0.8)))
  )

  res <- run_manual_example(
    c(
      'use "intreg.dta", clear',
      'display "FIT_BEGIN"',
      "fmm 2, nolog: intreg yl yu x, offset(off)",
      'display "FIT_END"',
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)'
    ),
    dta_files = list("intreg.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "E_N"), sum(keep))
  expect_manual_num_approx(res, "E_LL", o$ll, tol = 2e-2)
  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  expect_manual_any_class_coef(fit, "^\\s*x\\s+", c(o$par[3], o$par[6]), tol = 2e-2, label = "intreg x")
})
