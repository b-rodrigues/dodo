# R oracle tests for pctile/xtile (Hyndman-Fan type = 2 default and type = 6 altdef)
# and split / egen concat() (vs tidyr::separate_wider_delim() and tidyr::unite()).

run_dm_oracle <- function(df_in, stata_cmds) {
  workdir <- tempfile("dodo-xtile-split-")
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
  out <- haven::zap_formats(haven::zap_label(haven::zap_labels(
    haven::read_dta(file.path(workdir, "out.dta"))
  )))
  as.data.frame(out, stringsAsFactors = FALSE)
}

run_dm_expect_err <- function(df_in, stata_cmds) {
  workdir <- tempfile("dodo-xtile-err-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  haven::write_dta(df_in, file.path(workdir, "in.dta"))
  script <- file.path(workdir, "run.do")
  writeLines(c(
    'use "in.dta", clear',
    stata_cmds
  ), script)
  run_dodo(script, workdir = workdir)
}

test_that("pctile matches stats::quantile type=2 (default) and type=6 (altdef)", {
  df <- data.frame(
    x = c(10, 12, 12, 15, 19, 22, 25, 31, 40, NA_real_),
    w = c(1, 2, 1, 3, 1, 2, 1, 1, 2, 1),
    stringsAsFactors = FALSE
  )

  # Default unweighted -> type = 2
  got2 <- run_dm_oracle(df, "pctile p2 = x, nq(4)")
  exp2 <- as.numeric(stats::quantile(df$x, probs = c(0.25, 0.5, 0.75), type = 2, na.rm = TRUE, names = FALSE))
  expect_equal(as.numeric(got2$p2[1:3]), exp2, tolerance = 1e-5)
  expect_true(all(is.na(got2$p2[4:nrow(df)])))

  # altdef -> type = 6
  got6 <- run_dm_oracle(df, "pctile p6 = x, nq(4) altdef")
  exp6 <- as.numeric(stats::quantile(df$x, probs = c(0.25, 0.5, 0.75), type = 6, na.rm = TRUE, names = FALSE))
  expect_equal(as.numeric(got6$p6[1:3]), exp6, tolerance = 1e-5)
  expect_true(all(is.na(got6$p6[4:nrow(df)])))

  # Even-count dataset without ties to clearly distinguish type=2 vs type=6
  df_even <- data.frame(x = c(1, 2, 4, 7, 11, 16, 22, 29), stringsAsFactors = FALSE)
  got_e2 <- run_dm_oracle(df_even, "pctile p2 = x, nq(4)")
  got_e6 <- run_dm_oracle(df_even, "pctile p6 = x, nq(4) altdef")
  exp_e2 <- as.numeric(stats::quantile(df_even$x, probs = c(0.25, 0.5, 0.75), type = 2, names = FALSE))
  exp_e6 <- as.numeric(stats::quantile(df_even$x, probs = c(0.25, 0.5, 0.75), type = 6, names = FALSE))
  expect_false(isTRUE(all.equal(exp_e2, exp_e6)))
  expect_equal(as.numeric(got_e2$p2[1:3]), exp_e2, tolerance = 1e-5)
  expect_equal(as.numeric(got_e6$p6[1:3]), exp_e6, tolerance = 1e-5)

  # Weighted [fw=w] -> type = 2 on replicated observations
  got_w <- run_dm_oracle(df, "pctile pw = x [fw=w], nq(4)")
  keep <- !is.na(df$x)
  exp_w <- as.numeric(stats::quantile(rep(df$x[keep], df$w[keep]), probs = c(0.25, 0.5, 0.75), type = 2, names = FALSE))
  expect_equal(as.numeric(got_w$pw[1:3]), exp_w, tolerance = 1e-5)

  # altdef rejects weights
  res_err <- run_dm_expect_err(df, "pctile p = x [fw=w], nq(4) altdef")
  expect_false(identical(res_err$status, 0L))
})

test_that("xtile matches findInterval(..., left.open = TRUE) + 1 for type=2, type=6, and cutpoints()", {
  df <- data.frame(
    x = c(1, 2, 4, 7, 11, 16, 22, 29, NA_real_),
    w = c(1, 1, 1, 1, 1, 1, 1, 1, 1),
    cuts = c(3, 10, 20, rep(NA_real_, 6)),
    stringsAsFactors = FALSE
  )

  # Default -> type = 2
  got2 <- run_dm_oracle(df, "xtile q2 = x, nq(4)")
  c2 <- as.numeric(stats::quantile(df$x, probs = c(0.25, 0.5, 0.75), type = 2, na.rm = TRUE, names = FALSE))
  exp2 <- ifelse(is.na(df$x), NA_real_, as.numeric(findInterval(df$x, c2, left.open = TRUE) + 1L))
  expect_equal(as.numeric(got2$q2), exp2, tolerance = 0)

  # altdef -> type = 6
  got6 <- run_dm_oracle(df, "xtile q6 = x, nq(4) altdef")
  c6 <- as.numeric(stats::quantile(df$x, probs = c(0.25, 0.5, 0.75), type = 6, na.rm = TRUE, names = FALSE))
  exp6 <- ifelse(is.na(df$x), NA_real_, as.numeric(findInterval(df$x, c6, left.open = TRUE) + 1L))
  expect_equal(as.numeric(got6$q6), exp6, tolerance = 0)

  # cutpoints()
  got_c <- run_dm_oracle(df, "xtile qc = x, cutpoints(cuts)")
  cc <- sort(stats::na.omit(df$cuts))
  exp_c <- ifelse(is.na(df$x), NA_real_, as.numeric(findInterval(df$x, cc, left.open = TRUE) + 1L))
  expect_equal(as.numeric(got_c$qc), exp_c, tolerance = 0)

  # altdef rejects weights
  res_err <- run_dm_expect_err(df, "xtile q = x [fw=w], nq(4) altdef")
  expect_false(identical(res_err$status, 0L))
})

test_that("split matches tidyr::separate_wider_delim and egen concat matches tidyr::unite", {
  skip_if_not_installed("tidyr")

  df_split <- data.frame(
    raw = c("a,b,c", "d,e", "only"),
    stringsAsFactors = FALSE
  )
  got_sp <- run_dm_oracle(df_split, 'split raw, parse(",")')
  exp_sp <- as.data.frame(
    tidyr::separate_wider_delim(
      df_split,
      raw,
      delim = ",",
      names = c("raw1", "raw2", "raw3"),
      too_few = "align_start",
      cols_remove = FALSE
    ),
    stringsAsFactors = FALSE
  )
  for (nm in c("raw1", "raw2", "raw3")) {
    got_sp[[nm]][is.na(got_sp[[nm]])] <- ""
    exp_sp[[nm]][is.na(exp_sp[[nm]])] <- ""
  }
  expect_equal(got_sp[names(exp_sp)], exp_sp)

  df_cat <- data.frame(
    a = c("us", "fr", "de"),
    b = c("ny", "idf", "be"),
    c = c("01", "02", "03"),
    stringsAsFactors = FALSE
  )
  got_cat <- run_dm_oracle(df_cat, 'egen joined = concat(a b c), punct("-")')
  exp_cat <- as.data.frame(
    tidyr::unite(df_cat, "joined", a, b, c, sep = "-", remove = FALSE),
    stringsAsFactors = FALSE
  )
  expect_equal(got_cat[names(exp_cat)], exp_cat)
})
