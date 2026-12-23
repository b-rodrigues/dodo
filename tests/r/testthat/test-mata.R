test_that("Mata blocks and one-liners match exact OLS via st_data, cross, invsym, st_matrix, st_numscalar, st_local", {
  set.seed(20260840)
  n <- 120
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1.5 + 2.3 * x1 - 0.7 * x2 + rnorm(n, 0, 0.8)
  df <- data.frame(y = y, x1 = x1, x2 = x2)
  fit <- lm(y ~ x1 + x2, data = df)
  b_r <- coef(fit)
  se_r <- summary(fit)$coefficients[, "Std. Error"]

  tmp <- tempfile("dodo-mata-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "m.dta"))

  s <- file.path(tmp, "test_mata.do")
  writeLines(c(
    'use "m.dta", clear',
    'mata:',
    'y = st_data(., "y")',
    'X = st_data(., "x1 x2"), J(rows(y), 1, 1)',
    'XtX_inv = invsym(cross(X, X))',
    'b = XtX_inv * cross(X, y)',
    'e = y - X * b',
    's2 = sum(e :* e) / (rows(y) - cols(X))',
    'se = sqrt(diagonal(s2 * XtX_inv))',
    'st_matrix("b_mata", b\')',
    'st_matrix("se_mata", se\')',
    'st_numscalar("mata_s2", s2)',
    'st_local("mata_n", "120")',
    'end',
    'mata: st_numscalar("tr_I3", trace(I(3)))',
    'display "MB1=" %18.10f b_mata[1,1]',
    'display "MB2=" %18.10f b_mata[1,2]',
    'display "MBC=" %18.10f b_mata[1,3]',
    'display "MSE1=" %18.10f se_mata[1,1]',
    'display "MSE2=" %18.10f se_mata[1,2]',
    'display "MTR=" %18.10f tr_I3',
    'display "MLOC=" `mata_n\''
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("MB1"), unname(b_r["x1"]), tolerance = 1e-10)
  expect_equal(get_val("MB2"), unname(b_r["x2"]), tolerance = 1e-10)
  expect_equal(get_val("MBC"), unname(b_r["(Intercept)"]), tolerance = 1e-10)
  expect_equal(get_val("MSE1"), unname(se_r["x1"]), tolerance = 1e-10)
  expect_equal(get_val("MSE2"), unname(se_r["x2"]), tolerance = 1e-10)
  expect_equal(get_val("MTR"), 3.0, tolerance = 1e-12)
  expect_equal(get_val("MLOC"), 120)
})
