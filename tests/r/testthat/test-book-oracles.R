# Book-based oracle cases (Adkins & Hill, Long, Kohler/Kreuter/Haensch, Baum).
# Provenance: independently_verified (Python OLS / t test), NOT Stata output.
# Datasets are local-only (gitignored); a case is skipped when its .dta is absent.
# See tests/r/testthat/book-oracles/README.md.

book_num <- function(res, tag) {
  l <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
  if (length(l) == 0L) return(NA_real_)
  suppressWarnings(as.numeric(trimws(sub(paste0("^", tag, "="), "", l[[length(l)]]))))
}

book_oracle_dir <- function() {
  file.path(repo_root(), "tests", "r", "testthat", "book-oracles")
}

# Insert `display "m<i>_<key>=" ...` lines after each estimation command.
book_instrument <- function(lines, exp_models) {
  out <- character()
  i <- 0L
  fmt <- function(tag, expr) sprintf('display "%s=" %%21.15g (%s)', tag, expr)
  for (ln in lines) {
    out <- c(out, ln)
    if (grepl("^\\s*(reg|regress|xtreg)\\s", ln) && i < length(exp_models)) {
      i <- i + 1L
      m <- exp_models[[i]]
      fe <- grepl("^\\s*xtreg", ln)
      stats <- c(N = "e(N)", df_r = "e(df_r)")
      if (!fe) stats <- c(stats, r2 = "e(r2)", r2_a = "e(r2_a)", rmse = "e(rmse)",
                          F = "e(F)", rss = "e(rss)", mss = "e(mss)")
      if (fe) stats <- c(stats, groups = "e(N_g)")
      for (k in names(stats)) {
        if (!is.null(m[[k]])) out <- c(out, fmt(sprintf("m%d_%s", i, k), stats[[k]]))
      }
      for (v in names(m$coefficients)) {
        out <- c(out, fmt(sprintf("m%d_b_%s", i, v), sprintf("_b[%s]", v)),
                 fmt(sprintf("m%d_se_%s", i, v), sprintf("_se[%s]", v)))
      }
    }
  }
  out
}

book_check_models <- function(res, models) {
  for (i in seq_along(models)) {
    m <- models[[i]]
    for (k in setdiff(names(m), "coefficients")) {
      expect_equal(book_num(res, sprintf("m%d_%s", i, k)), m[[k]],
                   tolerance = 1e-9, info = sprintf("model %d %s", i, k))
    }
    for (v in names(m$coefficients)) {
      expect_equal(book_num(res, sprintf("m%d_b_%s", i, v)), m$coefficients[[v]]$coef,
                   tolerance = 1e-9, info = sprintf("model %d b[%s]", i, v))
      expect_equal(book_num(res, sprintf("m%d_se_%s", i, v)), m$coefficients[[v]]$se,
                   tolerance = 1e-9, info = sprintf("model %d se[%s]", i, v))
    }
  }
}

book_run_case <- function(case, extra = character(), models = NULL) {
  src <- file.path(book_oracle_dir(), case)
  dta <- list.files(src, pattern = "\\.dta$")
  skip_if(length(dta) == 0L, paste("dataset missing for", case))
  exp <- jsonlite::fromJSON(file.path(src, "expected.json"), simplifyVector = FALSE)

  workdir <- tempfile("dodo-book-")
  dir.create(workdir)
  file.copy(file.path(src, c(dta, "test.do")), workdir)
  do_lines <- readLines(file.path(workdir, "test.do"), warn = FALSE)
  if (!is.null(models)) do_lines <- book_instrument(do_lines, models)
  writeLines(c(do_lines, extra), file.path(workdir, "test.do"))

  res <- run_dodo(file.path(workdir, "test.do"), workdir = workdir, quiet = FALSE,
                  extra_args = "--allow-gui-noop")
  res$workdir <- workdir
  list(res = res, exp = exp)
}

for (case in c("adkins_hill_ch02_food_regression", "adkins_hill_ch04_log_wage_education",
               "baum_itsp2_housing_regression", "baum_itsp2_quadratic_age",
               "baum_itsp2_deaths_regression")) {
  local({
    case <- case
    test_that(paste("book oracle:", case), {
      ref <- bx_r_blocks(case)
      r <- book_run_case(case, models = ref)
      on.exit(unlink(r$res$workdir, recursive = TRUE), add = TRUE)
      expect_identical(r$res$status, 0L, info = r$res$output)
      book_check_models(r$res, ref)
    })
  })
}

for (case in c("adkins_hill_ch04_wheat_yield", "kohler_kreuter_daus4_income_models")) {
  local({
    case <- case
    test_that(paste("book oracle:", case), {
      models <- bx_r_blocks(case)
      r <- book_run_case(case, models = models)
      on.exit(unlink(r$res$workdir, recursive = TRUE), add = TRUE)
      expect_identical(r$res$status, 0L, info = r$res$output)
      book_check_models(r$res, models)
    })
  })
}

test_that("book oracle: baum_itsp2_grunfeld_fixed_effects (xtreg, fe)", {
  src <- file.path(book_oracle_dir(), "baum_itsp2_grunfeld_fixed_effects")
  exp <- jsonlite::fromJSON(file.path(src, "expected.json"), simplifyVector = FALSE)
  r <- book_run_case("baum_itsp2_grunfeld_fixed_effects", models = list(exp$results))
  on.exit(unlink(r$res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(r$res$status, 0L, info = r$res$output)
  book_check_models(r$res, list(r$exp$results))
})

test_that("book oracle: baum_itsp2_union_ttest", {
  extra <- c(
    'display "n0=" %21.15g (r(N_1))', 'display "n1=" %21.15g (r(N_2))',
    'display "mu0=" %21.15g (r(mu_1))', 'display "mu1=" %21.15g (r(mu_2))',
    'display "t=" %21.15g (r(t))', 'display "df=" %21.15g (r(df_t))',
    'display "p=" %21.15g (r(p))'
  )
  r <- book_run_case("baum_itsp2_union_ttest", extra = extra)
  on.exit(unlink(r$res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(r$res$status, 0L, info = r$res$output)
  e <- r$exp$results
  expect_equal(book_num(r$res, "n0"), e$group0_union0_N)
  expect_equal(book_num(r$res, "n1"), e$group1_union1_N)
  expect_equal(book_num(r$res, "mu0"), e$group0_union0_mean, tolerance = 1e-9)
  expect_equal(book_num(r$res, "mu1"), e$group1_union1_mean, tolerance = 1e-9)
  expect_equal(book_num(r$res, "t"), e$t, tolerance = 1e-8)
  expect_equal(book_num(r$res, "df"), e$df)
  expect_equal(book_num(r$res, "p"), e$p_two_sided, tolerance = 1e-6)
})

test_that("book oracle: long_workflow_ch04_returned_results (float storage)", {
  extra <- c(
    "quietly summarize age", 'display "N=" r(N)',
    'display "mean=" %21.15g (r(mean))', 'display "sd=" %21.15g (r(sd))',
    "quietly summarize age_mean", 'display "m1=" %21.15g (r(mean))',
    "quietly summarize age_meanV2", 'display "m2=" %21.15g (r(mean))'
  )
  r <- book_run_case("long_workflow_ch04_returned_results", extra = extra)
  on.exit(unlink(r$res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(r$res$status, 0L, info = r$res$output)
  e <- r$exp$results
  expect_equal(book_num(r$res, "N"), e$N)
  expect_equal(book_num(r$res, "mean"), e$age_mean, tolerance = 1e-9)
  expect_equal(book_num(r$res, "sd"), e$age_sd, tolerance = 1e-9)
  expect_equal(book_num(r$res, "m1"), e[["age_mean_minus_42.53785_mean"]], tolerance = 1e-8, scale = 1,
               info = "float-rounded age_mean")
  expect_lt(abs(book_num(r$res, "m2") - e$age_centered_with_r_mean_mean), 1e-5)
})
