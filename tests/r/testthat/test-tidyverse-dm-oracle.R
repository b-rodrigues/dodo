# Strictly 1-to-1 ground-truth oracle tests comparing Dodo Data Management commands
# against dplyr, tidyr, and base R.
#
# Key verified semantic equivalences / parameterizations:
#   - Quantiles/IQR: Stata default uses Hyndman-Fan type = 2 (NOT R's default type = 7).
#   - All-NA groups: Stata mean/sd/min/max/median/p25/p75/iqr/firstnm/lastnm return NA,
#     whereas sum and count return 0.
#   - expand n: matches tidyr::uncount(n) for n >= 1; for n <= 0 or NA, Stata keeps 1 row.
#   - gsort -x: matches dplyr::arrange(desc(x)) (missing last by default);
#     mfirst puts missing values first.
#   - bysort sum(x): running sum treats NA as 0 -> cumsum(coalesce(x, 0)).
#   - append: missing string cells are "" in Stata vs NA_character_ in dplyr::bind_rows().

normalize_dm_df <- function(df, sort_rows = TRUE) {
  out <- haven::zap_formats(haven::zap_label(haven::zap_labels(df)))
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  for (nm in names(out)) {
    if (is.integer(out[[nm]])) {
      out[[nm]] <- as.numeric(out[[nm]])
    }
  }
  if (sort_rows && nrow(out) > 0L && ncol(out) > 0L) {
    ord <- do.call(order, c(unname(out), list(na.last = TRUE)))
    out <- out[ord, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

run_dodo_df <- function(df_in, stata_cmds, extra_dfs = list()) {
  workdir <- tempfile("dodo-tidyverse-dm-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  haven::write_dta(df_in, file.path(workdir, "in.dta"))
  for (nm in names(extra_dfs)) {
    haven::write_dta(extra_dfs[[nm]], file.path(workdir, paste0(nm, ".dta")))
  }

  script <- file.path(workdir, "run.do")
  writeLines(c(
    'use "in.dta", clear',
    stata_cmds,
    'save "out.dta", replace'
  ), script)

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)
  haven::read_dta(file.path(workdir, "out.dta"))
}

stata_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
stata_sd <- function(x) if (sum(!is.na(x)) < 2L) NA_real_ else stats::sd(x, na.rm = TRUE)
stata_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
stata_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
stata_q2 <- function(x, p) {
  if (all(is.na(x))) NA_real_ else as.numeric(stats::quantile(x, probs = p, type = 2, na.rm = TRUE, names = FALSE))
}
stata_firstnm <- function(x) {
  idx <- which(!is.na(x))
  if (length(idx) == 0L) NA_real_ else x[idx[1L]]
}
stata_lastnm <- function(x) {
  idx <- which(!is.na(x))
  if (length(idx) == 0L) NA_real_ else x[idx[length(idx)]]
}

test_that("collapse matches dplyr::group_by() |> summarise() with type=2 quantiles, cw, and fweights", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")

  df <- data.frame(
    g = c(1, 1, 1, 1, 2, 2, 2, 3, 3),
    x = c(10, 20, 30, 50, NA_real_, 4, 12, NA_real_, NA_real_),
    y = c(1, 2, NA_real_, 4, 5, 6, 7, 8, 9),
    w = c(2, 1, 3, 1, 1, 2, 1, 1, 1),
    stringsAsFactors = FALSE
  )

  got <- run_dodo_df(
    df,
    paste(
      "collapse",
      "(mean) mx=x (sd) sdx=x (sum) sx=x (min) minx=x (max) maxx=x",
      "(count) nx=x (median) medx=x (p25) p25x=x (p75) p75x=x (iqr) iqrx=x",
      "(first) fx=x (last) lx=x (firstnm) fnmx=x (lastnm) lnmx=x,",
      "by(g)"
    )
  )

  expected <- df |>
    dplyr::group_by(g) |>
    dplyr::summarise(
      mx = stata_mean(x),
      sdx = stata_sd(x),
      sx = sum(x, na.rm = TRUE),
      minx = stata_min(x),
      maxx = stata_max(x),
      nx = sum(!is.na(x)),
      medx = stata_q2(x, 0.50),
      p25x = stata_q2(x, 0.25),
      p75x = stata_q2(x, 0.75),
      iqrx = stata_q2(x, 0.75) - stata_q2(x, 0.25),
      fx = dplyr::first(x),
      lx = dplyr::last(x),
      fnmx = stata_firstnm(x),
      lnmx = stata_lastnm(x),
      .groups = "drop"
    )

  got_n <- normalize_dm_df(got)
  exp_n <- normalize_dm_df(expected)
  expect_identical(sort(names(got_n)), sort(names(exp_n)))
  got_n <- got_n[names(exp_n)]

  exact_cols <- c("g", "sx", "minx", "maxx", "nx", "fx", "lx", "fnmx", "lnmx")
  float_cols <- c("mx", "sdx", "medx", "p25x", "p75x", "iqrx")
  expect_equal(got_n[exact_cols], exp_n[exact_cols], tolerance = 0)
  expect_equal(got_n[float_cols], exp_n[float_cols], tolerance = 1e-6)

  # Casewise deletion (cw)
  got_cw <- run_dodo_df(
    df,
    "collapse (mean) mx=x my=y (count) nx=x ny=y, by(g) cw"
  )
  exp_cw <- df |>
    tidyr::drop_na(x, y) |>
    dplyr::group_by(g) |>
    dplyr::summarise(
      mx = stata_mean(x),
      my = stata_mean(y),
      nx = sum(!is.na(x)),
      ny = sum(!is.na(y)),
      .groups = "drop"
    )
  got_cw_n <- normalize_dm_df(got_cw)[names(exp_cw)]
  exp_cw_n <- normalize_dm_df(exp_cw)
  expect_equal(got_cw_n[c("g", "nx", "ny")], exp_cw_n[c("g", "nx", "ny")], tolerance = 0)
  expect_equal(got_cw_n[c("mx", "my")], exp_cw_n[c("mx", "my")], tolerance = 1e-6)

  # Frequency weights [fw=w]
  got_fw <- run_dodo_df(
    df,
    "collapse (mean) mx=x (sum) sx=x (count) nx=x [fw=w], by(g)"
  )
  exp_fw <- df |>
    tidyr::uncount(weights = w) |>
    dplyr::group_by(g) |>
    dplyr::summarise(
      mx = stata_mean(x),
      sx = sum(x, na.rm = TRUE),
      nx = sum(!is.na(x)),
      .groups = "drop"
    )
  got_fw_n <- normalize_dm_df(got_fw)[names(exp_fw)]
  exp_fw_n <- normalize_dm_df(exp_fw)
  expect_equal(got_fw_n[c("g", "sx", "nx")], exp_fw_n[c("g", "sx", "nx")], tolerance = 0)
  expect_equal(got_fw_n["mx"], exp_fw_n["mx"], tolerance = 1e-6)
})

test_that("duplicates and contract match dplyr::distinct, add_count, count, and tidyr::complete", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")

  df <- data.frame(
    g = c(1, 1, 1, 2, 2, 1),
    k = c("a", "a", "b", "a", "a", "a"),
    val = c(10, 10, 20, 30, 40, 10),
    stringsAsFactors = FALSE
  )

  # duplicates drop (all cols) preserves first occurrence and row order
  got_dd <- run_dodo_df(df, "duplicates drop")
  exp_dd <- dplyr::distinct(df)
  expect_equal(normalize_dm_df(got_dd, sort_rows = FALSE), normalize_dm_df(exp_dd, sort_rows = FALSE), tolerance = 0)

  # duplicates drop g k, force keeps first row per (g, k)
  got_df <- run_dodo_df(df, "duplicates drop g k, force")
  exp_df <- dplyr::distinct(df, g, k, .keep_all = TRUE)
  expect_equal(normalize_dm_df(got_df, sort_rows = FALSE), normalize_dm_df(exp_df, sort_rows = FALSE), tolerance = 0)

  # duplicates tag g k, gen(dup)
  got_tag <- run_dodo_df(df, "duplicates tag g k, gen(dup)")
  exp_tag <- df |>
    dplyr::add_count(g, k, name = "_cnt") |>
    dplyr::mutate(dup = `_cnt` - 1) |>
    dplyr::select(-`_cnt`)
  expect_equal(normalize_dm_df(got_tag), normalize_dm_df(exp_tag), tolerance = 0)

  # contract with freq, percent, cfreq, cpercent
  got_c <- run_dodo_df(df, "contract g k, freq(f) percent(p) cfreq(cf) cpercent(cp)")
  exp_c <- df |>
    dplyr::count(g, k, name = "f") |>
    dplyr::arrange(g, k) |>
    dplyr::mutate(
      p = 100 * f / sum(f),
      cf = cumsum(f),
      cp = 100 * cf / sum(f)
    )
  got_cn <- normalize_dm_df(got_c, sort_rows = FALSE)[names(exp_c)]
  exp_cn <- normalize_dm_df(exp_c, sort_rows = FALSE)
  expect_equal(got_cn[c("g", "k", "f", "cf")], exp_cn[c("g", "k", "f", "cf")], tolerance = 0)
  expect_equal(got_cn[c("p", "cp")], exp_cn[c("p", "cp")], tolerance = 1e-5)

  # contract with zero
  got_cz <- run_dodo_df(df, "contract g k, freq(f) zero")
  exp_cz <- df |>
    dplyr::count(g, k, name = "f") |>
    tidyr::complete(g, k, fill = list(f = 0))
  expect_equal(normalize_dm_df(got_cz)[names(exp_cz)], normalize_dm_df(exp_cz), tolerance = 0)
})

test_that("fillin and expand match tidyr::complete and tidyr::uncount (incl. <=0/NA contrast)", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("tidyr")

  df_panel <- data.frame(
    g = c(1, 1, 2, NA_real_),
    t = c(2020, 2021, 2020, 2020),
    y = c(10, 20, 30, 40),
    stringsAsFactors = FALSE
  )

  got_fill <- run_dodo_df(df_panel, "fillin g t")
  exp_fill <- df_panel |>
    dplyr::mutate(`_fillin` = 0) |>
    tidyr::complete(g, t, fill = list(`_fillin` = 1))
  expect_equal(normalize_dm_df(got_fill)[names(exp_fill)], normalize_dm_df(exp_fill), tolerance = 0)

  # expand n for n >= 1 matches tidyr::uncount directly
  df_exp <- data.frame(
    id = c(1, 2, 3),
    n = c(1, 3, 2),
    v = c(10, 20, 30),
    stringsAsFactors = FALSE
  )
  got_e <- run_dodo_df(df_exp, "expand n")
  exp_e <- tidyr::uncount(df_exp, weights = n, .remove = FALSE)
  expect_equal(normalize_dm_df(got_e)[names(exp_e)], normalize_dm_df(exp_e), tolerance = 0)

  got_eg <- run_dodo_df(df_exp, "expand n, generate(is_dup)")
  exp_eg <- df_exp |>
    tidyr::uncount(weights = n, .remove = FALSE, .id = "copy_id") |>
    dplyr::mutate(is_dup = ifelse(copy_id == 1L, 0, 1)) |>
    dplyr::select(-copy_id)
  expect_equal(normalize_dm_df(got_eg)[names(exp_eg)], normalize_dm_df(exp_eg), tolerance = 0)

  # Stata edge case: n <= 0 or NA keeps 1 copy (unlike uncount which drops 0 / errors on negative or NA)
  df_edge <- data.frame(
    id = c(1, 2, 3, 4),
    n = c(0, -2, NA_real_, 3),
    stringsAsFactors = FALSE
  )
  got_ee <- run_dodo_df(df_edge, "expand n")
  exp_ee <- tidyr::uncount(
    df_edge,
    weights = pmax(dplyr::coalesce(floor(n), 1), 1),
    .remove = FALSE
  )
  expect_equal(normalize_dm_df(got_ee)[names(exp_ee)], normalize_dm_df(exp_ee), tolerance = 0)
})

test_that("gsort matches dplyr::arrange (missing last by default, first with mfirst)", {
  skip_if_not_installed("dplyr")

  df <- data.frame(
    id = c(1, 2, 3, 4, 5, 6),
    g = c(1, 1, 1, 2, 2, 2),
    x = c(10, NA_real_, 30, 5, NA_real_, 20),
    stringsAsFactors = FALSE
  )

  got_def <- run_dodo_df(df, "gsort +g -x +id")
  exp_def <- dplyr::arrange(df, g, dplyr::desc(x), id)
  expect_equal(
    normalize_dm_df(got_def, sort_rows = FALSE)[names(exp_def)],
    normalize_dm_df(exp_def, sort_rows = FALSE),
    tolerance = 0
  )

  got_mf <- run_dodo_df(df, "gsort +g -x +id, mfirst")
  exp_mf <- dplyr::arrange(df, g, !is.na(x), dplyr::desc(x), id)
  expect_equal(
    normalize_dm_df(got_mf, sort_rows = FALSE)[names(exp_mf)],
    normalize_dm_df(exp_mf, sort_rows = FALSE),
    tolerance = 0
  )
})

test_that("grouped window ops and egen match dplyr::group_by() |> mutate() and rowwise()", {
  skip_if_not_installed("dplyr")

  df <- data.frame(
    g = c(2, 1, 1, 2, 1, 3, 3),
    t = c(2, 1, 3, 1, 2, 1, 2),
    x = c(20, 10, NA_real_, 5, 30, NA_real_, NA_real_),
    stringsAsFactors = FALSE
  )

  got <- run_dodo_df(
    df,
    c(
      "bysort g (t): gen lag_x = x[_n-1]",
      "bysort g (t): gen lead_x = x[_n+1]",
      "bysort g (t): gen rn = _n",
      "bysort g (t): gen grp_n = _N",
      "bysort g (t): gen cs = sum(x)",
      "bysort g: egen tot0 = total(x)",
      "bysort g: egen totm = total(x), missing",
      "bysort g: egen mx = mean(x)",
      "bysort g: egen cnt = count(x)"
    )
  )

  exp <- df |>
    dplyr::arrange(g, t) |>
    dplyr::group_by(g) |>
    dplyr::mutate(
      lag_x = dplyr::lag(x),
      lead_x = dplyr::lead(x),
      rn = dplyr::row_number(),
      grp_n = dplyr::n(),
      cs = cumsum(dplyr::coalesce(x, 0)),
      tot0 = sum(x, na.rm = TRUE),
      totm = if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE),
      mx = stata_mean(x),
      cnt = sum(!is.na(x))
    ) |>
    dplyr::ungroup()

  got_n <- normalize_dm_df(got, sort_rows = FALSE)[names(exp)]
  exp_n <- normalize_dm_df(exp, sort_rows = FALSE)
  exact_cols <- c("g", "t", "x", "lag_x", "lead_x", "rn", "grp_n", "cs", "tot0", "totm", "cnt")
  expect_equal(got_n[exact_cols], exp_n[exact_cols], tolerance = 0)
  expect_equal(got_n["mx"], exp_n["mx"], tolerance = 1e-6)

  # Row-wise egen functions
  df_row <- data.frame(
    id = c(1, 2, 3),
    a = c(1, NA_real_, NA_real_),
    b = c(2, 4, NA_real_),
    c = c(NA_real_, 6, NA_real_),
    stringsAsFactors = FALSE
  )
  got_r <- run_dodo_df(
    df_row,
    c(
      "egen rt = rowtotal(a b c)",
      "egen rm = rowmean(a b c)",
      "egen rmiss = rowmiss(a b c)",
      "egen rnm = rownonmiss(a b c)"
    )
  )
  exp_r <- df_row |>
    dplyr::rowwise() |>
    dplyr::mutate(
      rt = sum(c(a, b, c), na.rm = TRUE),
      rm = stata_mean(c(a, b, c)),
      rmiss = sum(is.na(c(a, b, c))),
      rnm = sum(!is.na(c(a, b, c)))
    ) |>
    dplyr::ungroup()
  got_rn <- normalize_dm_df(got_r)[names(exp_r)]
  exp_rn <- normalize_dm_df(exp_r)
  expect_equal(got_rn[c("id", "a", "b", "c", "rt", "rmiss", "rnm")], exp_rn[c("id", "a", "b", "c", "rt", "rmiss", "rnm")], tolerance = 0)
  expect_equal(got_rn["rm"], exp_rn["rm"], tolerance = 1e-6)
})

test_that("append matches dplyr::bind_rows across mismatched columns and widened types", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    id = c(1L, 2L),
    code = c("abc", "def"),
    only1 = c(10.5, 20.5),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    id = c(3.5, 4.25),
    code = c("longstring", "z"),
    only2 = c("hi", "bye"),
    stringsAsFactors = FALSE
  )

  got <- run_dodo_df(
    df1,
    'append using "df2.dta"',
    extra_dfs = list(df2 = df2)
  )
  exp <- dplyr::bind_rows(df1, df2)

  got_n <- normalize_dm_df(got, sort_rows = FALSE)[names(exp)]
  exp_n <- normalize_dm_df(exp, sort_rows = FALSE)
  # Normalize Stata's empty string "" vs R's NA_character_ for missing string cells
  for (nm in names(exp_n)) {
    if (is.character(exp_n[[nm]])) {
      got_n[[nm]][is.na(got_n[[nm]])] <- ""
      exp_n[[nm]][is.na(exp_n[[nm]])] <- ""
    }
  }
  expect_equal(got_n, exp_n, tolerance = 0)
})
