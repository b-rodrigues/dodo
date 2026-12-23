test_that("program define with syntax, eclass/ereturn, sclass/sreturn, and left-side subscripts work", {
  df <- data.frame(x = c(10, 20, 30, 40), y = c(1, 2, 3, 4))

  res <- run_do_string(c(
    'use "input.dta", clear',
    'replace x[2] = 25',
    'replace x[_N] = 45',
    'assert x[2] == 25',
    'assert x[4] == 45',
    '',
    'program define myscale, rclass',
    '    syntax varname [if] [in], Mult(real 2.0) [ADD(integer 0) Verbose]',
    '    summarize `varlist\' `if\' `in\', meanonly',
    '    return scalar scaled = r(mean) * `mult\' + `add\'',
    '    return local flag "`verbose\'"',
    'end',
    '',
    'myscale x if y >= 2, m(3) add(5) v',
    'assert abs(r(scaled) - (((25 + 30 + 45) / 3) * 3 + 5)) < 1e-10',
    'assert r(flag) == "verbose"',
    '',
    'program define myeclass, eclass',
    '    syntax varlist(min=1)',
    '    ereturn scalar nvars = 2',
    '    ereturn local cmd "myeclass"',
    'end',
    'myeclass x y',
    'assert e(nvars) == 2',
    'assert e(cmd) == "myeclass"',
    '',
    'program define mysclass, sclass',
    '    syntax anything',
    '    sreturn local greeting "`anything\'"',
    'end',
    'mysclass hello world',
    'assert s(greeting) == "hello world"',
    '',
    'capture myscale x, unknownopt',
    'assert _rc != 0',
    'save "out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_identical(as.numeric(out$x), c(10, 25, 30, 45))
})
