test_that("reshape wide and reshape long round-trip accurately including unbalanced panels", {
  # Classic [D] reshape example: id x year with inc, ue, and constant sex
  long_df <- data.frame(
    id = c(1, 1, 2, 2, 2),
    year = c(80, 81, 80, 81, 82),
    sex = c(0, 0, 1, 1, 1),
    inc = c(5000, 5500, 2000, 2200, 3300),
    ue = c(0, 1, 1, 0, 0)
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "reshape wide inc ue, i(id) j(year)",
      'qui save "wide.dta", replace',
      "reshape long inc ue, i(id) j(year)",
      'qui save "long_back.dta", replace'
    ),
    input_df = long_df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  wide <- haven::read_dta(file.path(res$workdir, "wide.dta"))
  expect_identical(nrow(wide), 2L)
  expect_identical(as.numeric(wide$id), c(1, 2))
  expect_identical(as.numeric(wide$sex), c(0, 1))
  expect_identical(as.numeric(wide$inc80), c(5000, 2000))
  expect_identical(as.numeric(wide$inc81), c(5500, 2200))
  expect_identical(as.numeric(wide$inc82), c(NA_real_, 3300))
  expect_identical(as.numeric(wide$ue82), c(NA_real_, 0))

  long_back <- haven::read_dta(file.path(res$workdir, "long_back.dta"))
  expect_identical(nrow(long_back), 6L) # 2 ids x 3 years
  expect_identical(as.numeric(long_back$id), c(1, 1, 1, 2, 2, 2))
  expect_identical(as.numeric(long_back$year), c(80, 81, 82, 80, 81, 82))
  expect_identical(as.numeric(long_back$inc), c(5000, 5500, NA_real_, 2000, 2200, 3300))
})

test_that("reshape enforces uniqueness and constant-within-i rules per [D] reshape", {
  # Duplicate (i, j) in long form must error
  dup_ij <- data.frame(id = c(1, 1), year = c(80, 80), inc = c(100, 200))
  res_dup <- run_do_string(
    c('qui use "input.dta", clear', "reshape wide inc, i(id) j(year)"),
    input_df = dup_ij
  )
  on.exit(unlink(res_dup$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_dup$status != 0L)

  # Unmentioned variable varying within i must error
  varying <- data.frame(id = c(1, 1), year = c(80, 81), inc = c(100, 200), other = c(1, 2))
  res_var <- run_do_string(
    c('qui use "input.dta", clear', "reshape wide inc, i(id) j(year)"),
    input_df = varying
  )
  on.exit(unlink(res_var$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_var$status != 0L)
})

test_that("reshape long supports string j() suffixes", {
  wide_s <- data.frame(
    id = c(1, 2),
    val_a = c(10, 20),
    val_b = c(30, 40)
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "reshape long val_, i(id) j(kind) string",
      'qui save "out.dta", replace'
    ),
    input_df = wide_s
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.numeric(out$id), c(1, 1, 2, 2))
  expect_identical(as.character(out$kind), c("a", "b", "a", "b"))
  expect_identical(as.numeric(out$val_), c(10, 30, 20, 40))
})
