test_that("string and utility functions match Stata semantics", {
  df <- data.frame(
    s = c("  Hello, World!  ", "foo_bar", "123.5", ""),
    x = c(1, 5, 10, NA_real_),
    stringsAsFactors = FALSE
  )

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "gen str20 trimmed = strtrim(s)",
      "gen str20 lower = strlower(strtrim(s))",
      "gen str20 upper = strupper(strtrim(s))",
      "gen str10 sub = substr(strtrim(s), 1, 5)",
      "gen str10 sub_neg = substr(strtrim(s), -3, 3)",
      "gen int slen = strlen(strtrim(s))",
      'gen int pos = strpos(strtrim(s), "World")',
      'gen str20 replaced = subinstr(strtrim(s), "World", "Dodo", .)',
      "gen double as_num = real(s)",
      "gen str10 as_str = string(x)",
      "gen byte in_l = inlist(x, 1, 10)",
      "gen byte in_r = inrange(x, 2, 10)",
      "gen double m_min = min(x, 3)",
      "gen double m_max = max(x, 3)",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.character(out$trimmed), c("Hello, World!", "foo_bar", "123.5", ""))
  expect_identical(as.character(out$lower), c("hello, world!", "foo_bar", "123.5", ""))
  expect_identical(as.character(out$upper), c("HELLO, WORLD!", "FOO_BAR", "123.5", ""))
  expect_identical(as.character(out$sub), c("Hello", "foo_b", "123.5", ""))
  expect_identical(as.character(out$sub_neg), c("ld!", "bar", "3.5", ""))
  expect_identical(as.numeric(out$slen), c(13, 7, 5, 0))
  expect_identical(as.numeric(out$pos), c(8, 0, 0, 0))
  expect_identical(as.character(out$replaced), c("Hello, Dodo!", "foo_bar", "123.5", ""))
  expect_identical(as.numeric(out$as_num), c(NA_real_, NA_real_, 123.5, NA_real_))
  expect_identical(as.character(out$as_str), c("1", "5", "10", "."))
  expect_identical(as.numeric(out$in_l), c(1, 0, 1, 0))
  expect_identical(as.numeric(out$in_r), c(0, 1, 1, 0))
  # Stata min()/max() ignore missing arguments!
  expect_identical(as.numeric(out$m_min), c(1, 3, 3, 3))
  expect_identical(as.numeric(out$m_max), c(3, 5, 10, 3))
})

test_that("clonevar, isid, mvdecode, and mvencode work with labels and extended missings", {
  df <- data.frame(
    id = c(1L, 2L, 3L, 4L),
    x = c(10, -99, 999, 20)
  )
  attr(df$x, "label") <- "Raw score"
  attr(df$x, "format.stata") <- "%9.2f"

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "isid id",
      "clonevar x_copy = x",
      "mvdecode x, mv(-99 = .a \\ 999 = .)",
      "assert x == .a in 2",
      "assert missing(x) in 3",
      "mvencode x, mv(.a = -99 \\ . = -88)",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(attr(out$x_copy, "label", exact = TRUE), "Raw score")
  expect_identical(attr(out$x_copy, "format.stata", exact = TRUE), "%9.2f")
  expect_identical(as.numeric(out$x), c(10, -99, -88, 20))

  # isid fails when missing or duplicate
  df_dup <- data.frame(id = c(1, 1))
  res_dup <- run_do_string(c('qui use "input.dta", clear', "isid id"), input_df = df_dup)
  on.exit(unlink(res_dup$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_dup$status != 0L)
})
