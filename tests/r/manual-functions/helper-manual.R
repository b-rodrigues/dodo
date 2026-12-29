# Shared helpers for Functions Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Functions Reference Manual and are expected to fail while Dodo lacks the
# function or disagrees with the manual. Nothing here should be weakened to make
# Dodo pass.

suppressPackageStartupMessages(library(rhea))

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

# Extract the value of a `display "TAG=value"` line emitted by Dodo.
manual_tag <- function(res, tag) {
  lines <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
  if (length(lines) == 0L) {
    return(NA_character_)
  }
  trimws(sub(paste0("^", tag, "="), "", lines[[length(lines)]]))
}

manual_num <- function(res, tag) {
  suppressWarnings(as.numeric(manual_tag(res, tag)))
}

# Assert that at least one output line matches a regular expression. Includes
# the full Dodo output in the failure message to keep diagnosis straightforward.
expect_manual_output_match <- function(res, pattern) {
  expect_true(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

expect_manual_output_no_match <- function(res, pattern) {
  expect_false(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output unexpectedly matched manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Load one of the small datasets bundled with the repository.
manual_auto_df <- function() {
  auto_path <- file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  if (!file.exists(auto_path)) {
    stop("Required in-repo auto.dta fixture not found: ", auto_path)
  }
  haven::read_dta(auto_path)
}

# Read a documentation dataset as plain R data (zapping Stata value labels so
# numeric and character comparisons match the printed manual values directly).
manual_read_df <- function(name) {
  d <- as.data.frame(haven::read_dta(manual_data_path(name)))
  as.data.frame(lapply(d, function(x) {
    if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
    if (inherits(x, "Date")) {
      x <- as.numeric(x)
    } else if (inherits(x, "POSIXct")) {
      x <- as.numeric(x)
    } else if (is.factor(x)) {
      x <- as.character(x)
    } else {
      x <- unclass(x)
    }
    attributes(x) <- NULL
    x
  }), stringsAsFactors = FALSE, check.names = FALSE)
}

# Path to a Stata Press Stata 19 documentation dataset. Datasets are not
# committed; missing files are downloaded on demand into the gitignored
# tests/r/manual-data/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
  path <- file.path(data_dir, file_name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", file_name)
    tmp <- tempfile(pattern = "manual-dataset-", tmpdir = data_dir, fileext = ".dta")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    err <- NULL
    ok <- tryCatch(
      {
        utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
        TRUE
      },
      error = function(e) {
        err <<- conditionMessage(e)
        FALSE
      },
      warning = function(w) {
        err <<- conditionMessage(w)
        FALSE
      }
    )
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop(
        "Failed to download manual example dataset ", file_name, " from ", url,
        if (!is.null(err)) paste0(": ", err) else "",
        call. = FALSE
      )
    }
    if (!file.rename(tmp, path)) {
      unlink(tmp)
      stop("Could not move downloaded dataset into ", path, call. = FALSE)
    }
  }
  path
}

# Download a non-Stata documentation asset (for example a .raw or .do file)
# from https://www.stata-press.com/data/r19/ into the local data cache.
manual_asset_path <- function(name) {
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
  path <- file.path(data_dir, name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", name)
    tmp <- tempfile(pattern = "manual-asset-", tmpdir = data_dir)
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    ok <- tryCatch({
      utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop("Failed to download manual example asset ", name, " from ", url,
           call. = FALSE)
    }
    file.rename(tmp, path)
  }
  path
}

# Run a manual example in a fresh workdir with one or more downloaded .dta
# datasets copied into it under their original names. Extra input files (for
# example do-files or raw data created by the manual example) can be supplied
# in `files`, a named list mapping file names to character vectors of lines.
# Download and cache an arbitrary manual-linked asset by URL (for example the
# Stata Press sample files auto.parquet, auto.sas7bdat, or auto.sav).
manual_cached_url <- function(url, name = basename(url)) {
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
  path <- file.path(data_dir, name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(pattern = "manual-url-", tmpdir = data_dir, fileext = "-part")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    ok <- tryCatch({
      utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop("Failed to download manual asset ", url, call. = FALSE)
    }
    file.rename(tmp, path)
  }
  path
}

run_manual_example <- function(code, data = character(), files = list(),
                               files_raw = list(), dfs = list(),
                               local_files = list(), quiet = FALSE,
                               ignore_cd = TRUE) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  # Copy the in-repo auto.dta fixture only when requested via data = "auto".
  if ("auto" %in% data || "auto.dta" %in% data) {
    auto_path <- file.path(
      rhea::repo_root(),
      "corpus", "projects", "intro-stata-econ", "files",
      "stata_tutorial_files", "auto.dta"
    )
    if (!file.exists(auto_path)) {
      stop("auto.dta fixture not found at ", auto_path, call. = FALSE)
    }
    file.copy(auto_path, file.path(wd, "auto.dta"))
    data <- setdiff(data, c("auto", "auto.dta"))
  }
  for (name in data) {
    src <- if (grepl("\\.[A-Za-z0-9]+$", name) && !grepl("\\.dta$", name)) {
      manual_asset_path(name)
    } else {
      manual_data_path(name)
    }
    file.copy(src, file.path(wd, basename(src)))
  }
  for (name in names(files)) {
    dest <- file.path(wd, name)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[name]], dest)
  }
  for (name in names(files_raw)) {
    dest <- file.path(wd, name)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    writeBin(files_raw[[name]], dest)
  }
  for (name in names(dfs)) {
    dest <- file.path(wd, paste0(name, ".dta"))
    haven::write_dta(dfs[[name]], dest)
  }
  for (name in names(local_files)) {
    dest <- file.path(wd, name)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    file.copy(local_files[[name]], dest, overwrite = TRUE)
  }
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  res <- tryCatch(
    rhea::run_dodo(
      script = script_path,
      workdir = wd,
      ignore_cd = ignore_cd,
      quiet = quiet,
      extra_args = "--allow-gui-noop"
    ),
    error = function(e) {
      unlink(wd, recursive = TRUE)
      stop(e)
    }
  )
  res$workdir <- wd
  res
}

# ---------------------------------------------------------------------------
# Functions Reference Manual assertion helpers
# ---------------------------------------------------------------------------

# Return the raw text after `TAG=` without trimming surrounding whitespace.
manual_tag_raw <- function(res, tag) {
  lines <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
  if (length(lines) == 0L) {
    return(NA_character_)
  }
  sub(paste0("^", tag, "="), "", lines[[length(lines)]])
}

# Extract a string printed as `TAG=[value]`, preserving spaces inside value.
manual_string_tag <- function(res, tag) {
  raw <- manual_tag_raw(res, tag)
  if (is.na(raw)) {
    return(NA_character_)
  }
  if (!startsWith(raw, "[") || !endsWith(raw, "]")) {
    return(NA_character_)
  }
  substr(raw, 2L, nchar(raw) - 1L)
}

expect_fn_number <- function(res, expected, tag = "RESULT", tol = 1e-8) {
  got <- manual_num(res, tag)
  scale <- if (expected == 0) 1 else abs(expected)
  ok <- length(got) == 1L && !is.na(got) && is.finite(got) &&
    abs(got - expected) <= tol * scale
  expect_true(
    ok,
    info = paste0(
      "fn numeric mismatch for ", tag, ": got=", format(got, digits = 17),
      " expected=", format(expected, digits = 17), "\n--- Dodo output ---\n",
      res$output
    )
  )
}

expect_fn_string <- function(res, expected, tag = "RESULT") {
  got <- manual_string_tag(res, tag)
  expect_true(
    identical(got, expected),
    info = paste0(
      "fn string mismatch for ", tag, ": got='", got, "' expected='", expected,
      "'\n--- Dodo output ---\n", res$output
    )
  )
}

expect_fn_missing <- function(res, tag = "RESULT", extended = FALSE) {
  got <- manual_tag(res, tag)
  pattern <- if (extended) "^\\.[a-z]$" else "^\\.$"
  expect_true(
    length(got) == 1L && grepl(pattern, got),
    info = paste0(
      "fn missing mismatch for ", tag, ": got='", got,
      "'\n--- Dodo output ---\n", res$output
    )
  )
}

expect_fn_matrix <- function(res, expected, prefix = "M", tol = 1e-8) {
  expected <- as.matrix(expected)
  for (i in seq_len(nrow(expected))) {
    for (j in seq_len(ncol(expected))) {
      tag <- sprintf("%s%d%d", prefix, i, j)
      expect_fn_number(res, expected[i, j], tag = tag, tol = tol)
    }
  }
}

# ---------------------------------------------------------------------------
# R oracle helpers mirroring Stata (not R) semantics
# ---------------------------------------------------------------------------

stata_origin_date <- as.Date("1960-01-01")
stata_origin_dt <- as.POSIXct("1960-01-01 00:00:00", tz = "UTC")

stata_td <- function(date) {
  as.integer(as.Date(date) - stata_origin_date)
}

stata_ed_to_date <- function(ed) {
  stata_origin_date + as.integer(ed)
}

stata_tc <- function(dt) {
  as.numeric(as.POSIXct(dt, tz = "UTC") - stata_origin_dt) * 1000
}

stata_tc_to_posix <- function(tc) {
  stata_origin_dt + tc / 1000
}

stata_is_leap <- function(y) {
  (y %% 4L == 0L & y %% 100L != 0L) | y %% 400L == 0L
}

stata_ymd <- function(ed) {
  d <- stata_ed_to_date(ed)
  c(year = as.integer(format(d, "%Y")), month = as.integer(format(d, "%m")),
    day = as.integer(format(d, "%d")))
}

stata_doy <- function(ed) {
  d <- stata_ed_to_date(ed)
  as.integer(format(d, "%j"))
}

stata_dow <- function(ed) {
  as.integer(format(stata_ed_to_date(ed), "%w"))
}

stata_first_weekday_of_month <- function(m, y, d) {
  first <- as.Date(sprintf("%04d-%02d-01", y, m))
  dow0 <- as.integer(format(first, "%w"))
  target <- d
  if (is.character(target)) {
    target <- match(tolower(substr(target, 1, 3)),
                    c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  offset <- (as.integer(target) - dow0) %% 7L
  stata_td(first + offset)
}

stata_last_weekday_of_month <- function(m, y, d) {
  if (is.character(d)) {
    d <- match(tolower(substr(d, 1, 3)),
               c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  last <- seq(as.Date(sprintf("%04d-%02d-01", y, m)),
              by = "month", length.out = 2)[2] - 1
  dow <- as.integer(format(last, "%w"))
  offset <- (dow - as.integer(d)) %% 7L
  stata_td(last - offset)
}

stata_dofm <- function(em) {
  y <- 1960L + floor(em / 12)
  m <- em %% 12L + 1L
  stata_td(as.Date(sprintf("%04d-%02d-01", y, m)))
}

stata_mofd <- function(ed) {
  p <- stata_ymd(ed)
  (p[["year"]] - 1960L) * 12L + (p[["month"]] - 1L)
}

stata_dofq <- function(eq) {
  y <- 1960L + floor(eq / 4)
  q <- eq %% 4L + 1L
  stata_td(as.Date(sprintf("%04d-%02d-01", y, (q - 1L) * 3L + 1L)))
}

stata_qofd <- function(ed) {
  p <- stata_ymd(ed)
  (p[["year"]] - 1960L) * 4L + floor((p[["month"]] - 1L) / 3)
}

stata_dofh <- function(eh) {
  y <- 1960L + floor(eh / 2)
  h <- eh %% 2L + 1L
  stata_td(as.Date(sprintf("%04d-%02d-01", y, (h - 1L) * 6L + 1L)))
}

stata_hofd <- function(ed) {
  p <- stata_ymd(ed)
  (p[["year"]] - 1960L) * 2L + floor((p[["month"]] - 1L) / 6)
}

# Stata's weekly calendar: 52 weeks per year, week 1 starts 1 January.
stata_week_of_year <- function(ed) {
  pmin(floor((stata_doy(ed) - 1L) / 7L) + 1L, 52L)
}

stata_wofd <- function(ed) {
  p <- stata_ymd(ed)
  (p[["year"]] - 1960L) * 52L + stata_week_of_year(ed) - 1L
}

stata_dofw <- function(ew) {
  y <- 1960L + floor(ew / 52)
  w <- ew %% 52L + 1L
  stata_td(as.Date(sprintf("%04d-01-01", y))) + 7L * (w - 1L)
}

stata_round <- function(x, y = 1) {
  ifelse(is.na(y), NA_real_, ifelse(y == 0, x, floor(x / y + 0.5) * y))
}

stata_chop <- function(x, eps) {
  r <- stata_round(x)
  ifelse(is.na(x), x, ifelse(abs(x - r) < eps, r, x))
}

stata_clip <- function(x, a, b) {
  a2 <- ifelse(is.na(a), -Inf, a)
  b2 <- ifelse(is.na(b), Inf, b)
  ifelse(is.na(x), x, ifelse(a2 > b2, NA_real_, pmin(pmax(x, a2), b2)))
}

stata_reldif <- function(x, y) {
  ifelse(is.na(x) & is.na(y), 0, ifelse(is.na(x) | is.na(y), NA_real_,
                                         abs(x - y) / (abs(y) + 1)))
}

stata_autocode <- function(x, n, x0, x1) {
  if (n >= 8e307 || x0 >= 8e307 || x1 >= 8e307 || n <= 0 || x0 >= x1) return(NA_real_)
  if (x >= 8e307) return(x)
  if (x <= x0) return(x0 + (x1 - x0) / n)
  for (i in seq_len(n - 1)) {
    xmap <- x0 + i * (x1 - x0) / n
    if (x <= xmap) return(xmap)
  }
  x1
}

stata_irecode <- function(x, cuts) {
  cuts <- ifelse(is.na(cuts), Inf, cuts)
  if (is.na(x) || any(diff(cuts) < 0)) return(NA_real_)
  sum(x > cuts)
}

stata_recode <- function(x, cuts) {
  cuts <- ifelse(is.na(cuts), Inf, cuts)
  if (any(diff(cuts) < 0)) return(NA_real_)
  if (is.na(x)) return(x)
  idx <- which(x <= cuts)
  cuts[if (length(idx)) idx[1] else length(cuts)]
}

stata_laplace_pdf <- function(m, b, x) {
  1 / (2 * b) * exp(-abs(x - m) / b)
}

stata_laplace_cdf <- function(m, b, x) {
  ifelse(x < m, 0.5 * exp((x - m) / b), 1 - 0.5 * exp(-(x - m) / b))
}

stata_laplace_tail <- function(m, b, x) {
  1 - stata_laplace_cdf(m, b, x)
}

stata_invlaplace <- function(m, b, p) {
  ifelse(p <= 0.5, m + b * log(2 * p), m - b * log(2 * (1 - p)))
}

stata_invlaplacetail <- function(m, b, p) {
  ifelse(p <= 0.5, m - b * log(2 * p), m + b * log(2 * (1 - p)))
}

stata_igaussian_pdf <- function(m, a, x) {
  ifelse(x <= 0, 0, sqrt(a / (2 * pi * x^3)) *
           exp(-a * (x - m)^2 / (2 * m^2 * x)))
}

stata_igaussian_cdf <- function(m, a, x) {
  ifelse(x <= 0, 0, pnorm(sqrt(a / x) * (x / m - 1)) +
           exp(2 * a / m) * pnorm(-sqrt(a / x) * (x / m + 1)))
}

stata_igaussian_tail <- function(m, a, x) {
  ifelse(x <= 0, 1, 1 - stata_igaussian_cdf(m, a, x))
}

stata_invigaussian <- function(m, a, p, tail = FALSE) {
  f <- if (tail) function(x) stata_igaussian_tail(m, a, x) - p else
    function(x) stata_igaussian_cdf(m, a, x) - p
  uniroot(f, c(1e-12, max(10, 20 * m * sqrt(a))), tol = 1e-12)$root
}

stata_nbinomial_p <- function(n, k, p) {
  dnbinom(floor(k), size = n, prob = p)
}

stata_nbinomial_tail <- function(n, k, p) {
  k <- floor(k)
  ifelse(k <= 0, 1, pnbinom(k - 1, size = n, prob = p, lower.tail = FALSE))
}

stata_binomial_tail <- function(n, k, p) {
  k <- floor(k); n <- floor(n)
  ifelse(k <= 0, 1, ifelse(k > n, 0, pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)))
}

stata_poisson_tail <- function(m, k) {
  k <- floor(k)
  ifelse(k <= 0, 1, ppois(k - 1, lambda = m, lower.tail = FALSE))
}

stata_weibull_ph_cdf <- function(a, b, x, g = 0) {
  ifelse(x < g, 0, 1 - exp(-b * (x - g)^a))
}

stata_weibull_ph_tail <- function(a, b, x, g = 0) {
  ifelse(x < g, 1, exp(-b * (x - g)^a))
}

stata_weibull_ph_pdf <- function(a, b, x, g = 0) {
  ifelse(x < g, 0, b * a * (x - g)^(a - 1) * exp(-b * (x - g)^a))
}

stata_invweibull_ph <- function(a, b, p, g = 0, tail = FALSE) {
  q <- if (tail) p else 1 - p
  g + (-log(q) / b)^(1 / a)
}

stata_log_multigamma <- function(a, p) {
  p * (p - 1) / 4 * log(pi) + sum(lgamma(a - (seq_len(p) - 1) / 2))
}

stata_lndet <- function(M) {
  as.numeric(determinant(M, logarithm = TRUE)$modulus)
}

stata_lnmvnormalden <- function(M, V, X) {
  M <- as.numeric(M); X <- as.numeric(X); V <- as.matrix(V)
  n <- length(X)
  d <- X - M
  -0.5 * (n * log(2 * pi) + stata_lndet(V) + as.numeric(t(d) %*% solve(V, d)))
}

stata_lnwishartden <- function(df, V, X) {
  V <- as.matrix(V); X <- as.matrix(X)
  p <- nrow(V)
  if (df <= p - 1) return(NA_real_)
  0.5 * (df - p - 1) * stata_lndet(X) - 0.5 * sum(diag(solve(V, X))) -
    0.5 * df * p * log(2) - 0.5 * df * stata_lndet(V) -
    stata_log_multigamma(df / 2, p)
}

stata_lniwishartden <- function(df, V, X) {
  V <- as.matrix(V); X <- as.matrix(X)
  p <- nrow(V)
  if (df <= p - 1) return(NA_real_)
  -0.5 * (df + p + 1) * stata_lndet(X) -
    0.5 * sum(diag(solve(X, V))) +
    0.5 * df * stata_lndet(V) -
    0.5 * df * p * log(2) - stata_log_multigamma(df / 2, p)
}

stata_binormal <- function(h, k, rho) {
  f <- function(x) dnorm(x) * pnorm((k - rho * x) / sqrt(1 - rho^2))
  integrate(f, -Inf, h, rel.tol = 1e-10, abs.tol = 1e-12)$value
}

# Stata 19 `dunnettprob(k, df, x)` (Domain k >= 2) gives the probability that
# max_{j=1..k} |d_j| <= x where d_j are k many-to-one t-statistics with rho = 1/2.
stata_dunnettprob <- function(k, df, x) {
  if (x < 0) return(0)
  cond_scale <- Vectorize(function(s) {
    a <- sqrt(2) * x * s
    integrate(function(u) (pnorm(u + a) - pnorm(u - a))^k * dnorm(u),
              -Inf, Inf, rel.tol = 1e-10)$value
  })
  integrate(function(s) cond_scale(s) * dchisq(s^2 * df, df) * 2 * df * s,
            0, Inf, rel.tol = 1e-10)$value
}

stata_invdunnettprob <- function(k, df, p) {
  uniroot(function(x) stata_dunnettprob(k, df, x) - p,
          c(1e-8, 1e3), tol = 1e-12)$root
}

# Per Stata 19 [FN] String functions: if n < 5 (and no "."), n defaults to 5.
stata_abbrev <- function(s, n) {
  if (is.na(n)) return(s)
  if (grepl(".", s, fixed = TRUE) && n < 8) n <- 8
  if (n < 5) n <- 5
  w <- nchar(s, type = "chars")
  if (w <= n) return(s)
  paste0(substr(s, 1L, n - 2L), "~", substr(s, w, w))
}

stata_word <- function(s, n) {
  if (is.na(n)) return("")
  w <- if (!nzchar(s)) character(0) else strsplit(s, " ", fixed = TRUE)[[1]]
  w <- w[nzchar(w)]
  n <- as.integer(n)
  if (n < 0) n <- length(w) + n + 1L
  if (n < 1L || n > length(w)) "" else w[n]
}

stata_wordcount <- function(s) {
  if (!nzchar(s)) return(0)
  sum(nzchar(strsplit(s, " ", fixed = TRUE)[[1]]))
}

# Per Stata 19 [FN] String functions, wordbreaklocale() only accepts type 1 or 2
# and returns "" for any other type (including 0).
stata_wordbreaklocale <- function(loc, type) {
  if (!(type %in% c(1, 2))) return("")
  parts <- strsplit(trimws(loc), "[ _]+")[[1]]
  norm <- if (length(parts) < 2) tolower(parts[1]) else paste0(tolower(parts[1]), "_", toupper(parts[2]))
  if (type == 2) {
    # ICU dictionary-based word-break locales report their own language; others use "root".
    lang <- tolower(parts[1])
    if (lang %in% c("th", "lo", "my", "km", "ja", "zh")) return(lang)
    return("root")
  }
  norm
}

stata_year <- function(ed) {
  as.integer(format(stata_ed_to_date(ed), "%Y"))
}

stata_yearly <- function(s, order = "Y", year = NULL) {
  as.integer(s)
}

stata_yh <- function(Y, H) {
  (Y - 1960L) * 2L + (H - 1L)
}

stata_ym <- function(Y, M) {
  (Y - 1960L) * 12L + (M - 1L)
}

stata_yq <- function(Y, Q) {
  (Y - 1960L) * 4L + (Q - 1L)
}

stata_yw <- function(Y, W) {
  (Y - 1960L) * 52L + (W - 1L)
}

stata_yofd <- function(ed) {
  stata_year(ed)
}

stata_strproper <- function(s) {
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  out <- character(length(chars))
  prev_letter <- FALSE
  for (i in seq_along(chars)) {
    ch <- chars[i]
    is_l <- grepl("^[A-Za-z]$", ch)
    if (is_l) {
      out[i] <- if (prev_letter) tolower(ch) else toupper(ch)
    } else {
      out[i] <- ch
    }
    prev_letter <- is_l
  }
  paste(out, collapse = "")
}

stata_strtoname <- function(s, p = 1) {
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  ok <- grepl("^[A-Za-z0-9_]$", chars)
  chars[!ok] <- "_"
  out <- paste(chars, collapse = "")
  if (p != 0 && grepl("^[0-9]", out)) out <- paste0("_", out)
  substr(out, 1, 32)
}

stata_ustrtoname <- function(s, p = 1) {
  chars <- stringi::stri_split_boundaries(s, type = "character")[[1]]
  ok <- stringi::stri_detect_regex(chars, "^[\\p{L}\\p{N}_]$")
  chars[!ok] <- "_"
  out <- paste(chars, collapse = "")
  if (p != 0 && stringi::stri_detect_regex(out, "^[\\p{Nd}]")) {
    out <- paste0("_", out)
  }
  substr(out, 1, 32)
}

stata_soundex <- function(s, nara = FALSE) {
  s <- toupper(s)
  chars <- strsplit(s, "", fixed = TRUE)[[1]]
  chars <- chars[grepl("^[A-Z]$", chars)]
  if (!length(chars)) return("")
  code_map <- c(
    B = "1", F = "1", P = "1", V = "1",
    C = "2", G = "2", J = "2", K = "2", Q = "2", S = "2", X = "2", Z = "2",
    D = "3", T = "3", L = "4", M = "5", N = "5", R = "6"
  )
  first <- chars[1]
  out <- first
  prev <- unname(code_map[first])
  if (length(prev) == 0L || is.na(prev)) prev <- "0"
  hw <- c("H", "W")
  vowels <- c("A", "E", "I", "O", "U", "Y")
  for (ch in chars[-1]) {
    if (ch %in% vowels || ch %in% hw) {
      if (!nara) prev <- "0"
      next
    }
    cd <- unname(code_map[ch])
    if (length(cd) == 0L || is.na(cd)) next
    if (cd != prev) {
      out <- paste0(out, cd)
      prev <- cd
    }
  }
  substr(paste0(out, "000"), 1, 4)
}

stata_tobytes <- function(s, hex = FALSE) {
  bytes <- as.integer(charToRaw(s))
  if (hex) paste0(sprintf("\\x%02x", bytes), collapse = "") else
    paste0(sprintf("\\d%03d", bytes), collapse = "")
}

stata_ustrtohex <- function(s, n = 1) {
  cps <- utf8ToInt(s)
  if (!is.na(n) && n > 1) cps <- cps[-seq_len(min(length(cps), n - 1L))]
  paste0(vapply(cps, function(cp) {
    if (cp <= 0xffff) sprintf("\\u%04x", cp) else sprintf("\\U%08x", cp)
  }, character(1)), collapse = "")
}

stata_strmatch <- function(s1, s2) {
  pat <- gsub("([.^$|(){}+\\[\\]\\\\])", "\\\\\\1", s2)
  pat <- gsub("?", ".", pat, fixed = TRUE)
  pat <- gsub("*", ".*", pat, fixed = TRUE)
  as.integer(grepl(paste0("^", pat, "$"), s1, perl = TRUE))
}

stata_substr <- function(s, n1, n2) {
  len <- nchar(s, type = "bytes")
  if (is.na(n1)) return("")
  n1 <- as.integer(n1)
  if (n1 < 0) n1 <- len + n1 + 1L
  if (n1 < 1L || n1 > len) return("")
  if (is.na(n2)) return(substr(s, n1, len))
  n2 <- as.integer(n2)
  if (n2 <= 0L) return("")
  substr(s, n1, n1 + n2 - 1L)
}

stata_usubstr <- function(s, n1, n2) {
  chars <- stringi::stri_split_boundaries(s, type = "character")[[1]]
  len <- length(chars)
  if (is.na(n1)) return("")
  n1 <- as.integer(n1)
  if (n1 < 0) n1 <- len + n1 + 1L
  if (n1 < 1L || n1 > len) return("")
  if (is.na(n2)) return(paste(chars[n1:len], collapse = ""))
  n2 <- as.integer(n2)
  if (n2 <= 0L) return("")
  paste(chars[n1:min(len, n1 + n2 - 1L)], collapse = "")
}

stata_udstrlen <- function(s) {
  stringi::stri_width(s)
}

stata_udsubstr <- function(s, n1, n2) {
  chars <- stringi::stri_split_boundaries(s, type = "character")[[1]]
  if (is.na(n1)) return("")
  start <- as.integer(n1)
  if (start < 0L) start <- length(chars) + start + 1L
  if (start < 1L || start > length(chars)) return("")
  if (is.na(n2)) return(paste(chars[start:length(chars)], collapse = ""))
  remaining <- as.integer(n2)
  out <- character(0)
  i <- start
  while (i <= length(chars) && remaining > 0) {
    w <- stringi::stri_width(chars[i])
    if (w > remaining) break
    out <- c(out, chars[i])
    remaining <- remaining - w
    i <- i + 1L
  }
  paste(out, collapse = "")
}

stata_subinstr <- function(s1, s2, s3, n = NA) {
  if (!nzchar(s2)) return(s1)
  if (is.na(n)) return(gsub(s2, s3, s1, fixed = TRUE))
  n <- as.integer(n)
  if (n <= 0L) return(s1)
  pos <- gregexpr(s2, s1, fixed = TRUE)[[1]]
  if (length(pos) == 0L || pos[1] == -1L) return(s1)
  out <- s1
  for (p in rev(head(pos, n))) {
    out <- paste0(substr(out, 1, p - 1L), s3,
                  substr(out, p + nchar(s2), nchar(out)))
  }
  out
}

stata_subinword <- function(s1, s2, s3, n = NA) {
  toks <- strsplit(s1, " ", fixed = TRUE)[[1]]
  idx <- which(toks == s2)
  if (length(idx) == 0L) return(s1)
  if (is.na(n)) n <- length(idx)
  idx <- head(idx, as.integer(n))
  toks[idx] <- s3
  paste(toks, collapse = " ")
}

stata_cloglog <- function(x) log(-log(1 - x))
stata_invcloglog <- function(x) 1 - exp(-exp(x))
stata_logit <- function(x) log(x / (1 - x))
stata_invlogit <- function(x) exp(x) / (1 + exp(x))

stata_dgammapda <- function(a, x) {
  if (x < 0) return(0)
  integrate(function(t) dgamma(t, shape = a) * (log(t) - digamma(a)),
            0, x, rel.tol = 1e-12)$value
}

stata_dgammapdada <- function(a, x) {
  if (x < 0) return(0)
  integrate(function(t) dgamma(t, shape = a) *
              ((log(t) - digamma(a))^2 - trigamma(a)),
            0, x, rel.tol = 1e-11)$value
}

stata_dgammapdadx <- function(a, x) {
  if (x < 0) return(0)
  dgamma(x, shape = a) * (log(x) - digamma(a))
}

stata_dgammapdx <- function(a, x) {
  if (x < 0) return(0)
  dgamma(x, shape = a)
}

stata_dgammapdxdx <- function(a, x) {
  if (x < 0) return(0)
  dgamma(x, shape = a) * ((a - 1) / x - 1)
}

stata_dayssinceweekday <- function(ed, d) {
  if (is.character(d)) {
    d <- match(tolower(substr(d, 1, 3)),
               c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  (stata_dow(ed) - as.integer(d)) %% 7L
}

stata_daysuntilweekday <- function(ed, d) {
  if (is.character(d)) {
    d <- match(tolower(substr(d, 1, 3)),
               c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  (as.integer(d) - stata_dow(ed)) %% 7L
}

stata_nextweekday <- function(ed, d) {
  if (is.character(d)) {
    d <- match(tolower(substr(d, 1, 3)),
               c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  ed + ((as.integer(d) - stata_dow(ed) - 1L) %% 7L + 1L)
}

stata_previousweekday <- function(ed, d) {
  if (is.character(d)) {
    d <- match(tolower(substr(d, 1, 3)),
               c("sun", "mon", "tue", "wed", "thu", "fri", "sat")) - 1L
  }
  ed - ((stata_dow(ed) - as.integer(d) - 1L) %% 7L + 1L)
}

stata_datediff <- function(ed1, ed2, su, frac = FALSE) {
  if (ed2 < ed1) {
    return(-stata_datediff(ed2, ed1, su, frac = frac))
  }
  su <- tolower(su)
  if (su == "day") {
    # Both datediff() and datediff_frac() return integer day differences.
    return(as.numeric(trunc(ed2 - ed1)))
  }
  p1 <- stata_ymd(ed1); p2 <- stata_ymd(ed2)
  add_months_ed <- function(y, mo, d, k) {
    total <- (y * 12L + (mo - 1L)) + k
    ny <- total %/% 12L
    nm <- (total %% 12L) + 1L
    mdays <- c(31L, if ((ny %% 4L == 0L && ny %% 100L != 0L) || ny %% 400L == 0L) 29L else 28L,
               31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L)
    nd <- min(d, mdays[nm])
    as.numeric(as.Date(sprintf("%04d-%02d-%02d", ny, nm, nd)) - as.Date("1960-01-01"))
  }
  if (su == "month") {
    m <- (p2[["year"]] - p1[["year"]]) * 12L + p2[["month"]] - p1[["month"]]
    if (ed2 < add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], m)) m <- m - 1L
    if (!frac) return(as.numeric(m))
    anchor <- add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], m)
    next_anchor <- add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], m + 1L)
    return(as.numeric(m) + (ed2 - anchor) / (next_anchor - anchor))
  }
  y <- p2[["year"]] - p1[["year"]]
  if (ed2 < add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], y * 12L)) y <- y - 1L
  if (!frac) return(as.numeric(y))
  anchor <- add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], y * 12L)
  next_anchor <- add_months_ed(p1[["year"]], p1[["month"]], p1[["day"]], (y + 1L) * 12L)
  as.numeric(y) + (ed2 - anchor) / (next_anchor - anchor)
}

stata_timepart <- function(dt, su) {
  if (is.character(dt)) dt <- stata_tc(dt)
  p <- as.POSIXlt(stata_tc_to_posix(dt), tz = "UTC")
  su <- tolower(su)
  switch(su,
    year = p$year + 1900L,
    month = p$mon + 1L,
    day = p$mday,
    hour = p$hour,
    minute = p$min,
    second = floor(p$sec),
    millisecond = floor((p$sec - floor(p$sec)) * 1000)
  )
}

stata_hypergeom <- function(N, K, n, k, tail = FALSE) {
  k <- floor(k)
  if (tail) {
    if (k <= 0) return(1)
    phyper(k - 1, K, N - K, n, lower.tail = FALSE)
  } else {
    phyper(k, K, N - K, n)
  }
}

stata_nbetaden <- function(a, b, np, x) {
  if (x < 0 || x > 1) return(0)
  # Noncentral beta density as a Poisson-weighted mixture.
  sum(dpois(0:200, np / 2) * dbeta(x, a + 0:200, b))
}

stata_nchi2 <- function(df, np, x, tail = FALSE) {
  pchisq(x, df, ncp = np, lower.tail = !tail)
}

stata_nchi2den <- function(df, np, x) {
  # Poisson mixture of central chi-squared densities.
  sum(dpois(0:200, np / 2) * dchisq(x, df + 2 * (0:200)))
}

stata_nF <- function(df1, df2, np, f, tail = FALSE) {
  pf(f, df1, df2, ncp = np, lower.tail = !tail)
}

stata_nFden <- function(df1, df2, np, f) {
  df(f, df1, df2, ncp = np)
}

stata_nt <- function(df, np, t, tail = FALSE) {
  pt(t, df, ncp = np, lower.tail = !tail)
}

stata_ntden <- function(df, np, t) {
  dt(t, df, ncp = np)
}

stata_nibeta <- function(a, b, np, x) {
  if (x < 0) return(0)
  if (x > 1) return(1)
  sum(dpois(0:200, np / 2) * pbeta(x, a + 0:200, b))
}

stata_nbinomial_cdf <- function(n, k, p) {
  pnbinom(floor(k), size = n, prob = p)
}

stata_weibull_cdf <- function(a, b, x, g = 0) {
  ifelse(x < g, 0, 1 - exp(-((x - g) / b)^a))
}

stata_weibull_tail <- function(a, b, x, g = 0) {
  ifelse(x < g, 1, exp(-((x - g) / b)^a))
}

stata_weibull_pdf <- function(a, b, x, g = 0) {
  ifelse(x < g, 0, a / b * ((x - g) / b)^(a - 1) * exp(-((x - g) / b)^a))
}

stata_invweibull <- function(a, b, p, g = 0, tail = FALSE) {
  q <- if (tail) p else 1 - p
  g + b * (-log(q))^(1 / a)
}

stata_invexponential <- function(b, p, tail = FALSE) {
  if (tail) -b * log(p) else -b * log(1 - p)
}

stata_tukeyprob <- function(k, df, x) {
  stats::ptukey(x, nmeans = k, df = df)
}

stata_invtukeyprob <- function(k, df, p) {
  stats::qtukey(p, nmeans = k, df = df)
}

stata_invnormal <- function(p) qnorm(p)
stata_lnnormal <- function(z) pnorm(z, log.p = TRUE)
stata_lnnormalden <- function(x, mu = 0, sigma = 1) dnorm(x, mu, sigma, log = TRUE)
stata_lngamma <- function(x) lgamma(x)
stata_lnfactorial <- function(n) lgamma(n + 1)
stata_digamma <- function(x) digamma(x)
stata_trigamma <- function(x) trigamma(x)

stata_mat_diag <- function(M) diag(as.numeric(M))
stata_vec <- function(M) as.numeric(as.matrix(M))
stata_vech <- function(M) {
  M <- as.matrix(M); p <- nrow(M)
  as.numeric(M[lower.tri(M, diag = TRUE)])
}
stata_vecp <- function(M) {
  M <- as.matrix(M); p <- nrow(M)
  as.numeric(M[upper.tri(M, diag = TRUE)])
}
stata_mreldif <- function(X, Y) {
  X <- as.matrix(X); Y <- as.matrix(Y)
  if (any(is.na(X) != is.na(Y))) return(NA_real_)
  fin <- !is.na(X) & !is.na(Y)
  if (!any(fin)) return(0)
  max(abs(X[fin] - Y[fin]) / (abs(Y[fin]) + 1))
}

stata_gammaden <- function(a, b, g, x) {
  ifelse(x < g, 0, dgamma(x - g, shape = a, scale = b))
}

stata_gammap <- function(a, x) {
  pgamma(x, shape = a, rate = 1)
}

stata_gammaptail <- function(a, x) {
  pgamma(x, shape = a, rate = 1, lower.tail = FALSE)
}

stata_halfyearly <- function(s, order = "DMY", year = NULL) {
  s_trim <- trimws(tolower(s))
  if (grepl("^[0-9]{4}h[12]$", s_trim)) {
    yr <- as.integer(substr(s_trim, 1L, 4L))
    hf <- as.integer(substr(s_trim, 6L, 6L))
    return((yr - 1960L) * 2L + (hf - 1L))
  }
  d <- as.Date(s, format = "%d%b%Y")
  if (is.na(d)) d <- as.Date(s, format = "%m/%d/%Y")
  (as.integer(format(d, "%Y")) - 1960L) * 2L +
    ifelse(as.integer(format(d, "%m")) > 6L, 1L, 0L)
}

