# Cross-check Dodo's reshape long / reshape wide against tidyr's pivot_longer / pivot_wider.

normalize_reshape_df <- function(df) {
  out <- as.data.frame(haven::zap_labels(df), stringsAsFactors = FALSE)
  for (nm in names(out)) {
    if (is.integer(out[[nm]])) {
      out[[nm]] <- as.numeric(out[[nm]])
    }
  }
  if (nrow(out) > 0L && ncol(out) > 0L) {
    ord <- do.call(order, c(unname(out), list(na.last = TRUE)))
    out <- out[ord, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

expect_dodo_reshape_matches_tidyr <- function(df_in, stata_cmds, expected_df) {
  workdir <- tempfile("dodo-tidyr-reshape-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  haven::write_dta(df_in, file.path(workdir, "in.dta"))

  script <- file.path(workdir, "run.do")
  writeLines(c(
    'use "in.dta", clear',
    stata_cmds,
    'save "out.dta", replace'
  ), script)

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  got <- haven::read_dta(file.path(workdir, "out.dta"))
  expected <- as.data.frame(expected_df, stringsAsFactors = FALSE)

  expect_identical(sort(names(got)), sort(names(expected)))
  got <- got[names(expected)]

  expect_equal(normalize_reshape_df(got), normalize_reshape_df(expected), tolerance = 0)
}

test_that("reshape long with single stub and string j matches tidyr::pivot_longer", {
  skip_if_not_installed("tidyr")

  dfwide <- data.frame(
    id = c(1, 2, 3),
    stub1 = c(4.1, 3.3, NA_real_),
    stub2 = c(4.5, 3.0, 2.7),
    stringsAsFactors = FALSE
  )

  expected <- tidyr::pivot_longer(
    dfwide,
    cols = tidyr::starts_with("stub"),
    names_to = "variable",
    names_prefix = "stub",
    values_to = "stub"
  )

  expect_dodo_reshape_matches_tidyr(
    dfwide,
    'reshape long stub, i(id) j(variable) string',
    expected
  )

  # Non-numeric string suffixes
  dfwide_str <- data.frame(
    id = c(1, 2),
    stub_a = c(10.5, 20.5),
    stub_b = c(11.5, 21.5),
    stringsAsFactors = FALSE
  )
  expected_str <- tidyr::pivot_longer(
    dfwide_str,
    cols = tidyr::starts_with("stub_"),
    names_to = "variable",
    names_prefix = "stub_",
    values_to = "stub_"
  )
  expect_dodo_reshape_matches_tidyr(
    dfwide_str,
    'reshape long stub_, i(id) j(variable) string',
    expected_str
  )
})

test_that("reshape long with single stub and numeric j matches tidyr::pivot_longer", {
  skip_if_not_installed("tidyr")

  dfwide <- data.frame(
    id = c(1, 2),
    stub1 = c(4.1, 3.3),
    stub2 = c(4.5, 3.0),
    stringsAsFactors = FALSE
  )

  expected <- tidyr::pivot_longer(
    dfwide,
    cols = tidyr::starts_with("stub"),
    names_to = "time",
    names_prefix = "stub",
    names_transform = list(time = as.numeric),
    values_to = "stub"
  )

  expect_dodo_reshape_matches_tidyr(
    dfwide,
    'reshape long stub, i(id) j(time)',
    expected
  )
})

test_that("reshape wide with single stub and string or numeric j matches tidyr::pivot_wider", {
  skip_if_not_installed("tidyr")

  dflong <- data.frame(
    id = c(1, 1, 2, 2),
    variable = c("stub1", "stub2", "stub1", "stub2"),
    value = c(4.1, 4.5, 3.3, 3.0),
    stringsAsFactors = FALSE
  )

  expected_prefixed <- tidyr::pivot_wider(
    dflong,
    id_cols = id,
    names_from = variable,
    values_from = value,
    names_prefix = "value"
  )
  expect_dodo_reshape_matches_tidyr(
    dflong,
    'reshape wide value, i(id) j(variable) string',
    expected_prefixed
  )

  # Dropping the stub prefix via rename matches bare tidyr::pivot_wider()
  expected_bare <- tidyr::pivot_wider(
    dflong,
    id_cols = id,
    names_from = variable,
    values_from = value
  )
  expect_dodo_reshape_matches_tidyr(
    dflong,
    c(
      'reshape wide value, i(id) j(variable) string',
      'rename value* *'
    ),
    expected_bare
  )

  # Numeric j
  dflong_num <- data.frame(
    id = c(1, 1, 2, 2),
    year = c(2020, 2021, 2020, 2021),
    value = c(1.5, 2.5, 3.5, 4.5),
    stringsAsFactors = FALSE
  )
  expected_num <- tidyr::pivot_wider(
    dflong_num,
    id_cols = id,
    names_from = year,
    values_from = value,
    names_prefix = "value"
  )
  expect_dodo_reshape_matches_tidyr(
    dflong_num,
    'reshape wide value, i(id) j(year)',
    expected_num
  )
})

test_that("reshape long and wide with multiple stubs match tidyr", {
  skip_if_not_installed("tidyr")

  dfwide <- data.frame(
    id = c(1, 2, 3),
    inc80 = c(5000, 2000, 3000),
    inc81 = c(5500, 2200, 2000),
    ue80 = c(0, 1, 0),
    ue81 = c(1, 0, 1),
    stringsAsFactors = FALSE
  )

  expected_long <- tidyr::pivot_longer(
    dfwide,
    cols = tidyr::matches("^(inc|ue)\\d+$"),
    names_to = c(".value", "year"),
    names_pattern = "^(inc|ue)(\\d+)$",
    names_transform = list(year = as.numeric)
  )
  expect_dodo_reshape_matches_tidyr(
    dfwide,
    'reshape long inc ue, i(id) j(year)',
    expected_long
  )

  expected_wide <- tidyr::pivot_wider(
    expected_long,
    id_cols = id,
    names_from = year,
    values_from = c(inc, ue),
    names_sep = ""
  )
  expect_dodo_reshape_matches_tidyr(
    expected_long,
    'reshape wide inc ue, i(id) j(year)',
    expected_wide
  )
})

test_that("composite i() keys, constant columns, unbalanced panels, and string values match tidyr", {
  skip_if_not_installed("tidyr")

  # Composite i(country id) with constant string column
  dfwide <- data.frame(
    country = c("US", "US", "FR"),
    id = c(1, 2, 1),
    region = c("NA", "NA", "EU"),
    x1 = c(10, 20, 30),
    x2 = c(11, 21, 31),
    stringsAsFactors = FALSE
  )
  expected_long <- tidyr::pivot_longer(
    dfwide,
    cols = tidyr::starts_with("x"),
    names_to = "t",
    names_prefix = "x",
    names_transform = list(t = as.numeric),
    values_to = "x"
  )
  expect_dodo_reshape_matches_tidyr(
    dfwide,
    'reshape long x, i(country id) j(t)',
    expected_long
  )
  expected_wide <- tidyr::pivot_wider(
    expected_long,
    id_cols = c(country, id, region),
    names_from = t,
    values_from = x,
    names_prefix = "x"
  )
  expect_dodo_reshape_matches_tidyr(
    expected_long,
    'reshape wide x, i(country id) j(t)',
    expected_wide
  )

  # Unbalanced long panel -> missing cell filled with NA / .
  dflong_unbal <- data.frame(
    id = c(1, 1, 2),
    year = c(2020, 2021, 2020),
    val = c(10, 20, 30),
    stringsAsFactors = FALSE
  )
  expected_unbal <- tidyr::pivot_wider(
    dflong_unbal,
    id_cols = id,
    names_from = year,
    values_from = val,
    names_prefix = "val"
  )
  expect_dodo_reshape_matches_tidyr(
    dflong_unbal,
    'reshape wide val, i(id) j(year)',
    expected_unbal
  )

  # String value column (complete panel so missing-string "" vs NA does not differ)
  dfwide_s <- data.frame(
    id = c(1, 2),
    lbl1 = c("low", "high"),
    lbl2 = c("mid", "top"),
    stringsAsFactors = FALSE
  )
  expected_s_long <- tidyr::pivot_longer(
    dfwide_s,
    cols = tidyr::starts_with("lbl"),
    names_to = "wave",
    names_prefix = "lbl",
    names_transform = list(wave = as.numeric),
    values_to = "lbl"
  )
  expect_dodo_reshape_matches_tidyr(
    dfwide_s,
    'reshape long lbl, i(id) j(wave)',
    expected_s_long
  )
  expected_s_wide <- tidyr::pivot_wider(
    expected_s_long,
    id_cols = id,
    names_from = wave,
    values_from = lbl,
    names_prefix = "lbl"
  )
  expect_dodo_reshape_matches_tidyr(
    expected_s_long,
    'reshape wide lbl, i(id) j(wave)',
    expected_s_wide
  )
})

test_that("reshape round-trips wide->long->wide and long->wide->long match tidyr", {
  skip_if_not_installed("tidyr")

  dfwide <- data.frame(
    id = c(1, 2, 3),
    stub1 = c(4.1, 3.3, 5.0),
    stub2 = c(4.5, 3.0, NA_real_),
    stringsAsFactors = FALSE
  )
  rt_wide <- dfwide |>
    tidyr::pivot_longer(
      cols = tidyr::starts_with("stub"),
      names_to = "variable",
      names_prefix = "stub",
      values_to = "stub"
    ) |>
    tidyr::pivot_wider(
      id_cols = id,
      names_from = variable,
      values_from = stub,
      names_prefix = "stub"
    )
  expect_dodo_reshape_matches_tidyr(
    dfwide,
    c(
      'reshape long stub, i(id) j(variable) string',
      'reshape wide stub, i(id) j(variable) string'
    ),
    rt_wide
  )

  dflong <- data.frame(
    id = c(1, 1, 2, 2),
    variable = c("stub1", "stub2", "stub1", "stub2"),
    value = c(4.1, 4.5, 3.3, 3.0),
    stringsAsFactors = FALSE
  )
  rt_long <- dflong |>
    tidyr::pivot_wider(
      id_cols = id,
      names_from = variable,
      values_from = value,
      names_prefix = "value"
    ) |>
    tidyr::pivot_longer(
      cols = tidyr::starts_with("value"),
      names_to = "variable",
      names_prefix = "value",
      values_to = "value"
    )
  expect_dodo_reshape_matches_tidyr(
    dflong,
    c(
      'reshape wide value, i(id) j(variable) string',
      'reshape long value, i(id) j(variable) string'
    ),
    rt_long
  )
})
