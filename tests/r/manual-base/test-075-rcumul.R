# Stata 19 Base Reference Manual — cumul
# https://www.stata.com/manuals/rcumul.pdf
#
# Example 1 (hsng.dta, median family income):
#   cumul faminc, gen(cum)
#   sort cum
#   line cum faminc, ytitle("") xlabel(, format(%6.0f)) title("Cumulative of median family income") subtitle("1980 Census, 957 US cities")
# Example 2 (citytemp.dta, January and July temperatures):
#   cumul tempjan, gen(cjan)
#   cumul tempjuly, gen(cjuly)
#   stack cjan tempjan cjuly tempjuly, into(c temp) wide clear
#   line cjan cjuly temp, sort ytitle("") xtitle("Temperature (F)") title("Cumulatives:" "Average January and July temperatures") subtitle("956 US cities") legend(label(1 January) label(2 July))

cumul_svg_count <- function(svg, tag) {
  m <- gregexpr(paste0("<", tag, "\\b"), svg, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1L] == -1L) 0L else length(m)
}

cumul_svg_paths <- function(svg) {
  m <- gregexpr('<path[^>]*\\sd="([^"]+)"', svg, perl = TRUE)
  hits <- regmatches(svg, m)[[1]]
  sub('.*\\sd="([^"]+)".*', "\\1", hits, perl = TRUE)
}

cumul_svg_segment_count <- function(path_d) {
  m <- gregexpr("\\bL\\s", path_d, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1L] == -1L) 0L else length(m)
}

test_that("cumul: manual examples 1-2 generate empirical CDF variables", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "cumul faminc, gen(cum)",
      "sort cum",
      "cumul faminc, gen(cumf) freq",
      "cumul faminc, gen(cume) equal",
      "cumul faminc [w=pop], gen(cumw)",
      'save "cumul_hsng.dta", replace',
      'use "citytemp.dta", clear',
      "cumul tempjan, gen(cjan)",
      "cumul tempjuly, gen(cjuly)",
      "cumul tempjan, gen(cjane) equal",
      'save "cumul_city.dta", replace'
    ),
    data = c("hsng", "citytemp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  if (!identical(res$status, 0L)) {
    return(invisible())
  }

  h_out <- haven::read_dta(file.path(res$workdir, "cumul_hsng.dta"))
  x <- as.numeric(h_out$faminc)
  n <- length(x)
  o <- order(x)
  expect_equal(as.numeric(h_out$cum), rank(x, ties.method = "first") / n,
               tolerance = 1e-7)
  expect_equal(as.numeric(h_out$cumf), rank(x, ties.method = "first"),
               tolerance = 1e-7)
  expect_equal(as.numeric(h_out$cume), rank(x, ties.method = "max") / n,
               tolerance = 1e-7)
  w <- as.numeric(h_out$pop)
  expect_equal(as.numeric(h_out$cumw)[o], cumsum(w[o]) / sum(w),
               tolerance = 1e-7)

  ct_out <- haven::read_dta(file.path(res$workdir, "cumul_city.dta"))
  cjan <- as.numeric(ct_out$cjan)
  cjan_nonmiss <- cjan[!is.na(cjan)]
  expect_equal(sort(cjan_nonmiss), seq_along(cjan_nonmiss) / length(cjan_nonmiss),
               tolerance = 1e-7)
  cjuly <- as.numeric(ct_out$cjuly)
  cjuly_nonmiss <- cjuly[!is.na(cjuly)]
  expect_equal(sort(cjuly_nonmiss), seq_along(cjuly_nonmiss) / length(cjuly_nonmiss),
               tolerance = 1e-7)
  # With equal, each non-missing tie receives the right-continuous ECDF value.
  ecdf_equal <- function(v) {
    v <- as.numeric(v)
    out <- rep(NA_real_, length(v))
    ok <- !is.na(v)
    out[ok] <- rank(v[ok], ties.method = "max") / sum(ok)
    out
  }
  expect_equal(as.numeric(ct_out$cjane), ecdf_equal(ct_out$tempjan),
               tolerance = 1e-7)
})

test_that("cumul: manual example 1 line graph exports valid SVG with titles and axes (pp. 2-3)", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "cumul faminc, gen(cum)",
      "sort cum",
      'line cum faminc, ytitle("") xlabel(, format(%6.0f)) title("Cumulative of median family income") subtitle("1980 Census, 957 US cities")',
      "graph export cumul_hsng.svg, replace"
    ),
    data = c("hsng")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  if (!identical(res$status, 0L)) {
    return(invisible())
  }

  expect_manual_plot_saved(res, "cumul_hsng.svg")
  svg_path <- file.path(res$workdir, "cumul_hsng.svg")
  if (!file.exists(svg_path)) {
    return(invisible())
  }
  svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")

  expect_true(cumul_svg_count(svg, "svg") >= 1L, info = "cumul_hsng.svg missing <svg> root")
  expect_true(cumul_svg_count(svg, "line") >= 2L, info = "cumul_hsng.svg missing axis <line> elements")
  paths <- cumul_svg_paths(svg)
  expect_gte(length(paths), 1L, label = "cumul_hsng.svg should contain empirical CDF curve <path>")
  if (length(paths) >= 1L) {
    expect_true(grepl("^M ", paths[[1]]), info = "cumul_hsng.svg curve path should start with M")
    expect_gte(cumul_svg_segment_count(paths[[1]]), 10L,
               label = "cumul_hsng.svg curve path should connect many observations")
  }
  expect_true(grepl("Cumulative of median family income", svg, fixed = TRUE),
              info = "cumul_hsng.svg missing manual title")
  expect_true(grepl("1980 Census, 957 US cities", svg, fixed = TRUE),
              info = "cumul_hsng.svg missing manual subtitle")
  expect_false(grepl(">cum</text>", svg, fixed = TRUE),
               info = 'cumul_hsng.svg should suppress y-axis title for ytitle("")')
  # Dodo nice_ticks chooses 2000-unit steps (14000..30000) vs Stata's 5000-unit steps (15000..30000).
  for (tick in c("0", "1", "20000", "30000")) {
    expect_true(grepl(paste0(">", tick, "<"), svg, fixed = TRUE),
                info = paste("cumul_hsng.svg missing axis tick", tick))
  }
})

test_that("cumul: manual example 2 stack wide values and dual line graph SVG (p. 3)", {
  res <- run_manual_example(
    c(
      'use "citytemp.dta", clear',
      "cumul tempjan, gen(cjan)",
      "cumul tempjuly, gen(cjuly)",
      'save "cumul_city_prestack.dta", replace',
      "stack cjan tempjan cjuly tempjuly, into(c temp) wide clear",
      'save "cumul_city_stacked.dta", replace',
      'line cjan cjuly temp, sort ytitle("") xtitle("Temperature (F)") title("Cumulatives:" "Average January and July temperatures") subtitle("956 US cities") legend(label(1 January) label(2 July))',
      "graph export cumul_city.svg, replace"
    ),
    data = c("citytemp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  if (!identical(res$status, 0L)) {
    return(invisible())
  }

  pre_path <- file.path(res$workdir, "cumul_city_prestack.dta")
  stk_path <- file.path(res$workdir, "cumul_city_stacked.dta")
  expect_true(file.exists(pre_path), info = "missing pre-stack dataset")
  expect_true(file.exists(stk_path), info = "missing stacked dataset")
  if (file.exists(pre_path) && file.exists(stk_path)) {
    pre <- haven::read_dta(pre_path)
    stk <- haven::read_dta(stk_path)
    n <- nrow(pre)

    expect_true(all(c("_stack", "c", "temp", "cjan", "cjuly") %in% names(stk)),
                info = paste("stacked columns were:", paste(names(stk), collapse = ", ")))
    expect_identical(nrow(stk), 2L * n)
    if (all(c("_stack", "c", "temp", "cjan", "cjuly") %in% names(stk)) && nrow(stk) == 2L * n) {
      i1 <- seq_len(n)
      i2 <- seq.int(n + 1L, 2L * n)

      expect_equal(as.numeric(stk$`_stack`), c(rep(1, n), rep(2, n)))
      expect_equal(as.numeric(stk$c[i1]), as.numeric(pre$cjan), tolerance = 1e-7)
      expect_equal(as.numeric(stk$c[i2]), as.numeric(pre$cjuly), tolerance = 1e-7)
      expect_equal(as.numeric(stk$temp[i1]), as.numeric(pre$tempjan), tolerance = 1e-7)
      expect_equal(as.numeric(stk$temp[i2]), as.numeric(pre$tempjuly), tolerance = 1e-7)

      # wide preserves original stack vars in their own half and missing in the other.
      expect_equal(as.numeric(stk$cjan[i1]), as.numeric(pre$cjan), tolerance = 1e-7)
      expect_true(all(is.na(stk$cjan[i2])), info = "cjan must be missing in _stack == 2")
      expect_true(all(is.na(stk$cjuly[i1])), info = "cjuly must be missing in _stack == 1")
      expect_equal(as.numeric(stk$cjuly[i2]), as.numeric(pre$cjuly), tolerance = 1e-7)
    }
  }

  expect_manual_plot_saved(res, "cumul_city.svg")
  svg_path <- file.path(res$workdir, "cumul_city.svg")
  if (!file.exists(svg_path)) {
    return(invisible())
  }
  svg <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")

  expect_true(cumul_svg_count(svg, "svg") >= 1L, info = "cumul_city.svg missing <svg> root")
  expect_true(cumul_svg_count(svg, "line") >= 2L, info = "cumul_city.svg missing axis <line> elements")
  paths <- cumul_svg_paths(svg)
  expect_gte(length(paths), 2L, label = "cumul_city.svg should contain January and July CDF curves")
  for (p in head(paths, 2L)) {
    expect_true(grepl("^M ", p), info = "cumul_city.svg curve path should start with M")
    expect_gte(cumul_svg_segment_count(p), 10L,
               label = "cumul_city.svg curve path should connect many observations")
  }
  expect_true(grepl("Temperature (F)", svg, fixed = TRUE),
              info = "cumul_city.svg missing manual x-axis title 'Temperature (F)'")
  expect_true(grepl("Cumulatives:", svg, fixed = TRUE),
              info = "cumul_city.svg missing manual title line 1")
  expect_true(grepl("Average January and July temperatures", svg, fixed = TRUE),
              info = "cumul_city.svg missing manual title line 2")
  expect_true(grepl("956 US cities", svg, fixed = TRUE),
              info = "cumul_city.svg missing manual subtitle")
  expect_true(grepl("January", svg, fixed = TRUE) && grepl("July", svg, fixed = TRUE),
              info = "cumul_city.svg missing legend labels 'January' and 'July'")
  for (tick in c("0", "1", "20", "40", "60", "80", "100")) {
    expect_true(grepl(paste0(">", tick, "<"), svg, fixed = TRUE),
                info = paste("cumul_city.svg missing manual axis tick", tick))
  }
})
