# Regression tests for the external code review of commit 8487629:
#   1. non-ASCII text must never panic the interpreter
#   2. `logit ..., or` must print odds ratios (and honour the option)
#   3. logit/probit must print _cons, z, P>|z| and 95% CIs
#   4. regress with robust/cluster VCE prints a "Linear regression" header

run_snippet <- function(lines) {
  tf <- tempfile(fileext = ".do")
  writeLines(lines, tf)
  on.exit(unlink(tf), add = TRUE)
  run_dodo(tf, tempdir(), quiet = FALSE)
}

test_that("non-ASCII identifiers, strings and varlists do not panic (exit 101)", {
  res <- run_snippet(c(
    "clear",
    "set obs 5",
    "gen \u00e2ge = _n",
    "gen r\u00e9gion = mod(_n, 2)",
    "gen \u00e9t\u00e9 = _n * 2",
    "summarize \u00e9t\u00e9",
    "keep r\u00e9gion \u00e2ge",
    "display \"n\u00e9\"",
    "quietly summarize \u00e2ge",
    "display r(mean)"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_true(grepl("n\u00e9", paste(res$output, collapse = "\n"), fixed = TRUE))
})

test_that("commands starting with a multi-byte character fail gracefully, never panic", {
  res <- run_snippet(c("\u00e9\u00e9\u00e9 foo bar"))
  expect_false(res$status == 101L)
})

test_that("logit, or prints odds ratios; logit/probit print _cons with z, p and CI", {
  res <- run_snippet(c(
    "clear",
    "input y x",
    "0 1", "0 2", "1 3", "0 4", "1 5", "1 6", "0 2", "1 4", "1 7", "0 3",
    "end",
    "logit y x",
    "logit y x, or",
    "probit y x"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- unlist(strsplit(paste(res$output, collapse = "\n"), "\n", fixed = TRUE))

  # Fit the same model in R as an independent check of the numbers
  d <- data.frame(
    y = c(0, 0, 1, 0, 1, 1, 0, 1, 1, 0),
    x = c(1, 2, 3, 4, 5, 6, 2, 4, 7, 3)
  )
  fit <- glm(y ~ x, data = d, family = binomial())
  b <- unname(coef(fit)["x"])

  cons_lines <- grep("^\\s*_cons\\s+([|]\\s+)?-?[0-9.]", out, value = TRUE)
  expect_equal(length(cons_lines), 3L)  # logit, logit or, probit

  coef_x_lines <- grep("^\\s*x\\s+([|]\\s+)?-?[0-9.]", out, value = TRUE)
  expect_equal(length(coef_x_lines), 3L)
  first_num <- function(line) as.numeric(strsplit(trimws(sub("^\\s*\\S+\\s*([|]\\s*)?", "", line)), "\\s+")[[1]][1])
  expect_equal(first_num(coef_x_lines[1]), b, tolerance = 1e-5)         # raw coefficient
  expect_equal(first_num(coef_x_lines[2]), exp(b), tolerance = 1e-5)    # odds ratio
  expect_true(any(grepl("Odds ratio", out, fixed = TRUE)))
  expect_true(any(grepl("P>|z|", out, fixed = TRUE)))
  expect_true(any(grepl("95% conf. interval", out, fixed = TRUE)))
})

test_that("regress with robust/cluster VCE prints Linear regression header with F and p-values", {
  res <- run_snippet(c(
    "clear",
    "set seed 1",
    "set obs 60",
    "gen g = ceil(_n / 6)",
    "gen x = rnormal()",
    "gen y = 1 + 2 * x + rnormal()",
    "regress y x, vce(cluster g)",
    "regress y x"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  expect_true(grepl("Linear regression", out, fixed = TRUE))
  expect_true(grepl("Std. err. adjusted for 10 clusters in g", out, fixed = TRUE))
  expect_true(grepl("Prob > F", out, fixed = TRUE))
  expect_true(grepl("P>|t|", out, fixed = TRUE))
  # classical OLS keeps the ANOVA block
  expect_true(grepl("Residual", out, fixed = TRUE))
})

# ---------------------------------------------------------------------------
# Weights, abbreviations, wildcards: independent checks against R
# ---------------------------------------------------------------------------
weight_do <- c(
  "clear",
  "input annual_inc annual_exp wt y x",
  "10 1 2 0 1", "20 2 1 0 2", "30 3 3 1 3", "40 4 1 1 4", "50 5 2 1 2", "60 6 1 0 5",
  "end"
)
wd <- data.frame(
  annual_inc = c(10, 20, 30, 40, 50, 60), annual_exp = 1:6,
  wt = c(2, 1, 3, 1, 2, 1), y = c(0, 0, 1, 1, 1, 0), x = c(1, 2, 3, 4, 2, 5)
)

table_row <- function(out, name) {
  line <- grep(paste0("^\\s*", name, " [|]"), out, value = TRUE)[1]
  as.numeric(strsplit(trimws(sub("^[^|]*[|]", "", line)), "\\s+")[[1]])
}

split_lines <- function(res) unlist(strsplit(paste(res$output, collapse = "\n"), "\n", fixed = TRUE))

test_that("summarize [fweight|aweight] matches R on the replicated / normalised data", {
  res <- run_snippet(c(
    weight_do,
    "summarize annual_inc [fweight=wt]",
    "display \"FW_N=\" r(N) \" FW_MEAN=\" r(mean) \" FW_SD=\" %12.8f r(sd)",
    "summarize annual_inc [aweight=wt]",
    "display \"AW_N=\" r(N) \" AW_MEAN=\" r(mean) \" AW_SD=\" %12.8f r(sd)"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  num <- function(key) as.numeric(sub(paste0(".*", key, "=\\s*([-0-9.]+).*"), "\\1", regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.]+"), out))))

  rep_x <- rep(wd$annual_inc, wd$wt)
  expect_equal(num("FW_N"), length(rep_x))
  expect_equal(num("FW_MEAN"), mean(rep_x), tolerance = 1e-10)
  expect_equal(num("FW_SD"), sd(rep_x), tolerance = 1e-7)

  m <- weighted.mean(wd$annual_inc, wd$wt)
  aw_var <- sum(wd$wt * (wd$annual_inc - m)^2) / sum(wd$wt) * 6 / 5
  expect_equal(num("AW_N"), 6)
  expect_equal(num("AW_MEAN"), m, tolerance = 1e-10)
  expect_equal(num("AW_SD"), sqrt(aw_var), tolerance = 1e-7)
})

test_that("logit [fweight] and [pweight] match R glm and a hand-built sandwich", {
  res <- run_snippet(c(weight_do, "logit y x [fweight=wt]", "logit y x [pweight=wt]"))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- split_lines(res)
  xr <- grep("^\\s*x\\s+([|]\\s+)?-?[0-9.]", out, value = TRUE)
  expect_equal(length(xr), 2L)
  parse <- function(line) as.numeric(strsplit(trimws(sub("^\\s*\\S+\\s*([|]\\s*)?", "", line)), "\\s+")[[1]])

  fit <- glm(y ~ x, data = wd, family = binomial(), weights = wt)
  s <- summary(fit)$coefficients
  fw <- parse(xr[1])
  expect_equal(fw[1], unname(s["x", "Estimate"]), tolerance = 1e-5)
  expect_equal(fw[2], unname(s["x", "Std. Error"]), tolerance = 1e-5)

  # pweights: same coefficients, Stata-style robust variance with n/(n-1), n = #obs
  X <- cbind(x = wd$x, `(Intercept)` = 1)
  mu <- fitted(fit)
  bread <- solve(crossprod(X, X * (wd$wt * mu * (1 - mu))))
  sc <- X * (wd$wt * (wd$y - mu))
  V <- bread %*% crossprod(sc) %*% bread * (6 / 5)
  pw <- parse(xr[2])
  expect_equal(pw[1], fw[1], tolerance = 1e-8)
  expect_equal(pw[2], sqrt(V[1, 1]), tolerance = 1e-5)
})

test_that("variable abbreviations and wildcards resolve; ambiguity is an error", {
  res <- run_snippet(c(
    weight_do,
    "summarize annual_i annual_e",
    "summarize annual*",
    "regress y annual_i",
    "capture summarize ann",
    "display \"RC=\" _rc"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  expect_true(grepl("annual_inc", out, fixed = TRUE))
  expect_true(grepl("annual_exp", out, fixed = TRUE))
  expect_true(grepl("RC=111", out, fixed = TRUE))
  fit <- lm(y ~ annual_inc, data = wd)
  line <- split_lines(res)
  coef_start <- grep("Coefficient", line, fixed = TRUE)[1]
  expect_false(is.na(coef_start))
  inc_line <- grep("^\\s*annual_inc\\s+", line[seq.int(coef_start, length(line))], value = TRUE)[1]
  b <- as.numeric(strsplit(trimws(sub("^\\s*annual_inc\\s+", "", inc_line)), "\\s+")[[1]])
  expect_equal(b[1], unname(coef(fit)["annual_inc"]), tolerance = 1e-5)
})

test_that("malformed display arguments are errors with rc 198", {
  for (bad in c("display (((", "display 1 +", "display (1+2")) {
    res <- run_snippet(c("capture noisily display 1", bad))
    expect_true(res$status != 0L, info = bad)
  }
  res <- run_snippet(c("capture display (((", "display \"RC=\" _rc"))
  expect_true(grepl("RC=198", paste(res$output, collapse = "\n"), fixed = TRUE))
})

test_that("tabulate [fweight] matches replicated R table, chi2 and group means; rejects non-fweight", {
  res <- run_snippet(c(
    "clear",
    "input g h x w",
    "1 0 10 2", "1 1 20 3", "2 0 30 1", "2 1 40 4", "3 0 50 0",
    "end",
    "tabulate g [fweight=w]",
    "display \"ONE_N=\" r(N) \" ONE_R=\" r(r)",
    "tabulate g h [fw=w], chi2",
    "display \"TWO_N=\" r(N) \" TWO_CHI2=\" %12.8f r(chi2)",
    "tabulate g [fw=w], summarize(x)",
    "capture tabulate g [aweight=w]",
    "display \"AW_RC=\" _rc",
    "capture tabulate g [pweight=w]",
    "display \"PW_RC=\" _rc"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  num <- function(key) as.numeric(sub(paste0(".*", key, "=\\s*([-0-9.]+).*"), "\\1", regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.]+"), out))))

  g_rep <- rep(c(1, 1, 2, 2, 3), c(2, 3, 1, 4, 0))
  h_rep <- rep(c(0, 1, 0, 1, 0), c(2, 3, 1, 4, 0))
  x_rep <- rep(c(10, 20, 30, 40, 50), c(2, 3, 1, 4, 0))
  chi <- suppressWarnings(chisq.test(table(g_rep, h_rep), correct = FALSE))

  expect_equal(num("ONE_N"), length(g_rep))
  expect_equal(num("ONE_R"), 2)
  expect_equal(num("TWO_N"), length(g_rep))
  expect_equal(num("TWO_CHI2"), unname(chi$statistic), tolerance = 1e-6)
  expect_true(grepl("AW_RC=101", out, fixed = TRUE))
  expect_true(grepl("PW_RC=101", out, fixed = TRUE))

  lines <- split_lines(res)
  g1_sum <- grep("^\\s*1 [|]\\s+[0-9]+\\.[0-9]+\\s+[0-9]+\\.[0-9]+\\s+5\\s*$", lines, value = TRUE)
  expect_equal(length(g1_sum), 1L)
  vals <- as.numeric(strsplit(trimws(sub("^[^|]*[|]", "", g1_sum)), "\\s+")[[1]])
  expect_equal(vals[1], mean(x_rep[g_rep == 1]), tolerance = 1e-4)
  expect_equal(vals[2], sd(x_rep[g_rep == 1]), tolerance = 1e-4)
})

test_that("xtreg, areg and ologit print full coefficient tables with p-values and CIs", {
  res <- run_snippet(c(
    "clear",
    "input id t y x o",
    "1 1 2.1 1 0", "1 2 4.3 2 1", "1 3 5.8 3 2",
    "2 1 3.0 1 0", "2 2 5.2 2 1", "2 3 7.1 3 2",
    "3 1 1.5 1 0", "3 2 3.1 2 1", "3 3 4.9 3 1",
    "4 1 4.2 1 0", "4 2 6.0 2 2", "4 3 8.3 3 2",
    "end",
    "xtset id t",
    "xtreg y x, fe level(90)",
    "xtreg y x, re",
    "areg y x, absorb(id)",
    "ologit o x, or"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  lines <- split_lines(res)
  out <- paste(lines, collapse = "\n")
  expect_equal(length(grep("^\\s*x\\s+([|]\\s*)?[-.0-9]", lines)), 4L)
  expect_true(grepl("P>|t|", out, fixed = TRUE))
  expect_true(grepl("P>|z|", out, fixed = TRUE))
  expect_true(grepl("[90% conf. interval]", out, fixed = TRUE))
  expect_true(grepl("[95% conf. interval]", out, fixed = TRUE))
  expect_true(grepl("Odds ratio", out, fixed = TRUE))
})

test_that("contract, nomiss drops missing groups and ksmirnov, exact fails with rc 198", {
  res <- run_snippet(c(
    "clear",
    "input g x",
    "1 10", "1 20", "2 30", ". 40",
    "end",
    "contract g, nomiss",
    "display \"ROWS=\" _N",
    "clear",
    "input g x",
    "0 1", "0 2", "1 3", "1 4",
    "end",
    "capture ksmirnov x, by(g) exact",
    "display \"KS_RC=\" _rc"
  ))
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  expect_true(grepl("ROWS=2", out, fixed = TRUE))
  expect_true(grepl("KS_RC=198", out, fixed = TRUE))
})
