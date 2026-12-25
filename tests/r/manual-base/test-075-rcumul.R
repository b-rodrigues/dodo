# Stata 19 Base Reference Manual — cumul
# https://www.stata.com/manuals/rcumul.pdf
#
# Example 1 (hsng.dta, median family income):
#   cumul faminc, gen(cum)
#   sort cum
#   line cum faminc, ...
# Example 2 (citytemp.dta, January and July temperatures):
#   cumul tempjan, gen(cjan)
#   cumul tempjuly, gen(cjuly)
#   stack cjan tempjan cjuly tempjuly, into(c temp) wide clear
#
# The printed manual examples are graphs, so the tests verify the generated
# empirical CDF variables and the documented freq/equal/weighted variants.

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

  h_in <- haven::read_dta(manual_data_path("hsng"))
  h_out <- haven::read_dta(file.path(res$workdir, "cumul_hsng.dta"))
  x <- as.numeric(h_in$faminc)
  n <- length(x)
  o <- order(x)
  expect_equal(as.numeric(h_out$cum), rank(x, ties.method = "first") / n,
               tolerance = 1e-7)
  expect_equal(as.numeric(h_out$cumf), rank(x, ties.method = "first"),
               tolerance = 1e-7)
  expect_equal(as.numeric(h_out$cume), rank(x, ties.method = "max") / n,
               tolerance = 1e-7)
  w <- as.numeric(h_in$pop)
  expect_equal(as.numeric(h_out$cumw), cumsum(w[o]) / sum(w),
               tolerance = 1e-7)

  ct_in <- haven::read_dta(manual_data_path("citytemp"))
  ct_out <- haven::read_dta(file.path(res$workdir, "cumul_city.dta"))
  expect_equal(sort(as.numeric(ct_out$cjan)), seq_len(nrow(ct_in)) / nrow(ct_in),
               tolerance = 1e-7)
  expect_equal(sort(as.numeric(ct_out$cjuly)), seq_len(nrow(ct_in)) / nrow(ct_in),
               tolerance = 1e-7)
  # With equal, each tie receives the right-continuous ECDF value.
  ecdf_equal <- function(v) {
    v <- as.numeric(v)
    ave(rank(v, ties.method = "max"), v, FUN = function(z) z / length(v))
  }
  expect_equal(as.numeric(ct_out$cjane), ecdf_equal(ct_in$tempjan),
               tolerance = 1e-7)
})
