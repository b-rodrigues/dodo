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

  cons_lines <- grep("^\\s*_cons [|]", out, value = TRUE)
  expect_equal(length(cons_lines), 3L)  # logit, logit or, probit

  coef_x_lines <- grep("^\\s*x [|]", out, value = TRUE)
  expect_equal(length(coef_x_lines), 3L)
  first_num <- function(line) as.numeric(strsplit(trimws(sub("^[^|]*[|]", "", line)), "\\s+")[[1]][1])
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
  expect_true(grepl("Residual |", out, fixed = TRUE))
})
