# Cross-check Dodo's merge, joinby, and cross against dplyr's join verbs.
#
# Note on many-to-many semantics:
#   dplyr's *_join() verbs produce the Cartesian product within equal-key groups,
#   which corresponds to Stata's `joinby` (NOT `merge m:m`, which pairs rows
#   positionally and repeats the last row of the shorter group).

normalize_join_df <- function(df) {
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

expect_dodo_matches_dplyr <- function(df1, df2, stata_cmds, expected_df) {
  workdir <- tempfile("dodo-dplyr-join-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  haven::write_dta(df1, file.path(workdir, "df1.dta"))
  haven::write_dta(df2, file.path(workdir, "df2.dta"))

  script <- file.path(workdir, "run.do")
  writeLines(c(
    'use "df1.dta", clear',
    stata_cmds,
    'save "out.dta", replace'
  ), script)

  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)

  got <- haven::read_dta(file.path(workdir, "out.dta"))
  expected <- as.data.frame(expected_df, stringsAsFactors = FALSE)

  expect_identical(sort(names(got)), sort(names(expected)))
  got <- got[names(expected)]

  expect_equal(normalize_join_df(got), normalize_join_df(expected), tolerance = 0)
}

test_that("merge 1:1 matches dplyr full/left/right/inner/semi/anti joins", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    v1 = c(1, 2, 3, 4),
    x = c(10, 20, NA_real_, 40),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    v1 = c(2, 3, 5),
    y = c(200, 300, 500),
    stringsAsFactors = FALSE
  )

  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(master matched using) nogenerate',
    dplyr::full_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(master matched) nogenerate',
    dplyr::left_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(matched using) nogenerate',
    dplyr::right_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(matched) nogenerate',
    dplyr::inner_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(matched) keepusing(v1) nogenerate',
    dplyr::semi_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 using "df2.dta", keep(master) keepusing(v1) nogenerate',
    dplyr::anti_join(df1, df2, by = "v1")
  )
})

test_that("merge m:1 matches dplyr full/left/right/inner/semi/anti joins", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    v1 = c(1, 1, 2, 3, 4),
    x = c(10, 11, 20, 30, 40),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    v1 = c(1, 3, 5),
    y = c(100, 300, 500),
    stringsAsFactors = FALSE
  )

  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(master match using) nogenerate',
    dplyr::full_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(master match) nogenerate',
    dplyr::left_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(match using) nogenerate',
    dplyr::right_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(match) nogenerate',
    dplyr::inner_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(match) keepusing(v1) nogenerate',
    dplyr::semi_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge m:1 v1 using "df2.dta", keep(master) keepusing(v1) nogenerate',
    dplyr::anti_join(df1, df2, by = "v1")
  )
})

test_that("merge 1:m matches dplyr full/left/right/inner and deduplicated semi/anti joins", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    v1 = c(1, 2, 3),
    x = c(10, 20, 30),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    v1 = c(1, 1, 2, 4, 4),
    y = c(100, 101, 200, 400, 401),
    stringsAsFactors = FALSE
  )

  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:m v1 using "df2.dta", keep(master match using) nogenerate',
    dplyr::full_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:m v1 using "df2.dta", keep(master match) nogenerate',
    dplyr::left_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:m v1 using "df2.dta", keep(match using) nogenerate',
    dplyr::right_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:m v1 using "df2.dta", keep(match) nogenerate',
    dplyr::inner_join(df1, df2, by = "v1")
  )
  # When df2 has duplicate keys, deduplicate df2 before 1:1/m:1 to match semi_join / anti_join
  expect_dodo_matches_dplyr(
    df1, df2,
    c(
      'use "df2.dta", clear',
      'keep v1',
      'duplicates drop v1, force',
      'save "df2_keys.dta", replace',
      'use "df1.dta", clear',
      'merge 1:1 v1 using "df2_keys.dta", keep(match) nogenerate'
    ),
    dplyr::semi_join(df1, df2, by = "v1")
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    c(
      'use "df2.dta", clear',
      'keep v1',
      'duplicates drop v1, force',
      'save "df2_keys.dta", replace',
      'use "df1.dta", clear',
      'merge 1:1 v1 using "df2_keys.dta", keep(master) nogenerate'
    ),
    dplyr::anti_join(df1, df2, by = "v1")
  )
})

test_that("cross matches dplyr::cross_join", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    a = c(1, 2, NA_real_),
    label = c("alpha", "beta", "gamma"),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    b = c(10, 20),
    flag = c("x", "y"),
    stringsAsFactors = FALSE
  )

  expect_dodo_matches_dplyr(
    df1, df2,
    'cross using "df2.dta"',
    dplyr::cross_join(df1, df2)
  )
})

test_that("joinby matches dplyr many-to-many joins and differs from merge m:m", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    v1 = c(1, 1, 1, 2, 2, 3),
    mv = c(10, 20, 30, 40, 50, 60),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    v1 = c(1, 1, 2, 2, 2, 4),
    uv = c(100, 200, 300, 400, 500, 600),
    stringsAsFactors = FALSE
  )

  full_exp <- dplyr::full_join(df1, df2, by = "v1", relationship = "many-to-many")
  left_exp <- dplyr::left_join(df1, df2, by = "v1", relationship = "many-to-many")
  right_exp <- dplyr::right_join(df1, df2, by = "v1", relationship = "many-to-many")
  inner_exp <- dplyr::inner_join(df1, df2, by = "v1", relationship = "many-to-many")

  expect_equal(nrow(full_exp), 14L) # 3*2 + 2*3 + 1 + 1

  expect_dodo_matches_dplyr(
    df1, df2,
    c('joinby v1 using "df2.dta", unmatched(both)', 'drop _merge'),
    full_exp
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    c('joinby v1 using "df2.dta", unmatched(master)', 'drop _merge'),
    left_exp
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    c('joinby v1 using "df2.dta", unmatched(using)', 'drop _merge'),
    right_exp
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'joinby v1 using "df2.dta", unmatched(none)',
    inner_exp
  )

  # Contrast with Stata `merge m:m`: positional pairing + repeating shorter group's last row -> 8 rows, not 14
  workdir <- tempfile("dodo-mm-vs-dplyr-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  haven::write_dta(df1, file.path(workdir, "df1.dta"))
  haven::write_dta(df2, file.path(workdir, "df2.dta"))
  script <- file.path(workdir, "mm.do")
  writeLines(c(
    'use "df1.dta", clear',
    'merge m:m v1 using "df2.dta", nogenerate',
    'save "out.dta", replace'
  ), script)
  res <- run_dodo(script, workdir = workdir)
  expect_identical(res$status, 0L, info = res$output)
  mm_got <- haven::read_dta(file.path(workdir, "out.dta"))
  expect_equal(nrow(mm_got), 8L)
  expect_false(nrow(mm_got) == nrow(full_exp))
})

test_that("multi-key and missing-key joins match dplyr", {
  skip_if_not_installed("dplyr")

  df1 <- data.frame(
    v1 = c(1, 1, 2, 3),
    v2 = c("a", "b", "a", "c"),
    x = c(10, 20, 30, 40),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    v1 = c(1, 2, 4),
    v2 = c("a", "b", "d"),
    y = c(100, 200, 400),
    stringsAsFactors = FALSE
  )

  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 v2 using "df2.dta", keep(master match using) nogenerate',
    dplyr::full_join(df1, df2, by = c("v1", "v2"))
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 v2 using "df2.dta", keep(master match) nogenerate',
    dplyr::left_join(df1, df2, by = c("v1", "v2"))
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 v2 using "df2.dta", keep(match) nogenerate',
    dplyr::inner_join(df1, df2, by = c("v1", "v2"))
  )
  expect_dodo_matches_dplyr(
    df1, df2,
    'merge 1:1 v1 v2 using "df2.dta", keep(master) keepusing(v1 v2) nogenerate',
    dplyr::anti_join(df1, df2, by = c("v1", "v2"))
  )

  # Stata matches `.` to `.` in merge keys, corresponding to dplyr's na_matches = "na"
  na1 <- data.frame(v1 = c(1, NA_real_, 2), x = c(10, 20, 30), stringsAsFactors = FALSE)
  na2 <- data.frame(v1 = c(NA_real_, 2, 3), y = c(200, 300, 400), stringsAsFactors = FALSE)
  expect_dodo_matches_dplyr(
    na1, na2,
    'merge 1:1 v1 using "df2.dta", keep(master match using) nogenerate',
    dplyr::full_join(na1, na2, by = "v1", na_matches = "na")
  )
  expect_dodo_matches_dplyr(
    na1, na2,
    'merge 1:1 v1 using "df2.dta", keep(match) nogenerate',
    dplyr::inner_join(na1, na2, by = "v1", na_matches = "na")
  )
})
