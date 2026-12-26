# Stata 19 Base Reference Manual — bsample
# https://www.stata.com/manuals/rbsample.pdf
#
# Examples 1-8 use bsample1.dta (2,392 male and 3,418 female patients; 5,810 obs).
# Examples 9-10 use bsample2.dta (76 obs across 5 clusters A-E and 2 strata).
#
# Deterministic counts and messages from the manual:
#   Example 1: bsample 200 -> count 200
#   Example 2: bsample 200, strata(female) -> Male 200, Female 200, Total 400
#   Example 3: nsamp = cond(female,300,200); bsample nsamp, strata(female)
#              -> Male 200, Female 300, Total 500
#   Example 4: tabulate female -> Male 2,392 / Female 3,418 / Total 5,810
#              bsample round(0.1*_N), strata(female)
#              -> Male 239 (41.14), Female 342 (58.86), Total 581 (100.00)
#   Example 5: bsample 200 if female -> Female 200 (100.00), Total 200 (100.00)
#   Example 6: set seed 1234; generate fw = .; bsample 200 if female, weight(fw)
#              -> (5,810 missing values generated)
#              -> tabulate fw female with header "Indicator for female",
#                 comma-formatted totals 2,392 / 3,418 / 5,810, fw*freq sum = 200
#                 (specific split 192/4 depends on Stata's PRNG draw order)
#   Example 7: expand 2; bsample, strata(female)
#              -> (5,810 observations created)
#              -> Male 4,784 (41.17), Female 6,836 (58.83), Total 11,620 (100.00)
#   Example 8: count if !female; local nmale = r(N); expand 2 if female;
#              generate nsamp = cond(female,2*`nmale',`nmale'); bsample nsamp, strata(female)
#              -> 2,392; (3,418 observations created)
#              -> Male 2,392 (33.33), Female 4,784 (66.67), Total 7,176 (100.00)
#   Example 9: bsample2.dta
#              - tabstat x, stat(n mean) by(group): A..E + Total
#              - expand 3; bsample 8, cluster(group) -> r(498)
#                "resample size must not be greater than number of clusters"
#              - expandcl 2, generate(expgroup) cluster(group) + tabstat +
#                bsample 8, cluster(expgroup) weight(fw) + tabulate fw group
#   Example 10: bsample2.dta
#              - tabulate group strid
#              - expandcl 2, generate(expgroup) cluster(strid group)
#              - bsample 8, cluster(expgroup) str(strid) weight(fw)
#              - by strid, sort: tabulate fw group

test_that("bsample: examples 1-5 deterministic sampling counts", {
  res <- run_manual_example(
    c(
      'use "bsample1.dta", clear',
      "bsample 200",
      "count",
      'use "bsample1.dta", clear',
      "bsample 200, strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "generate nsamp = cond(female,300,200)",
      "bsample nsamp, strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "tabulate female",
      "bsample round(0.1*_N), strata(female)",
      "tabulate female",
      'use "bsample1.dta", clear',
      "bsample 200 if female",
      "tabulate female"
    ),
    data = "bsample1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: count 200.
  expect_manual_output_match(res, "(?m)^\\s*200\\s*$")

  # Example 2: 200 male and 200 female.
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(200, 50.00, 50.00), tol = 1e-2, label = "Ex 2 Male")
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(200, 50.00, 100.00), tol = 1e-2, label = "Ex 2 Female")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(400, 100.00), tol = 1e-2, label = "Ex 2 Total")

  # Example 3: 200 male and 300 female.
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(200, 40.00, 40.00), tol = 1e-2, label = "Ex 3 Male")
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(300, 60.00, 100.00), tol = 1e-2, label = "Ex 3 Female")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(500, 100.00), tol = 1e-2, label = "Ex 3 Total")

  # Example 4: baseline table (comma-formatted) and proportional 10% sample.
  expect_manual_output_match(res, "Male\\s+2,392\\s+41\\.17\\s+41\\.17")
  expect_manual_output_match(res, "Female\\s+3,418\\s+58\\.83\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+5,810\\s+100\\.00")
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(239, 41.14, 41.14), tol = 1e-2, label = "Ex 4 Male")
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(342, 58.86, 100.00), tol = 1e-2, label = "Ex 4 Female")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(581, 100.00), tol = 1e-2, label = "Ex 4 Total")

  # Example 5: 200 female patients only.
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(200, 100.00, 100.00), tol = 1e-2, label = "Ex 5 Female")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(200, 100.00), tol = 1e-2, label = "Ex 5 Total")
})

test_that("bsample: example 6 frequency weights, formatting, and seed reproducibility", {
  run_ex6 <- function() {
    run_manual_example(
      c(
        'use "bsample1.dta", clear',
        "set seed 1234",
        "generate fw = .",
        "bsample 200 if female, weight(fw)",
        "tabulate fw female",
        "quietly summarize fw if !female",
        'display "MALE_FW_MIN=" r(min)',
        'display "MALE_FW_MAX=" r(max)',
        'display "MALE_N=" r(N)',
        "quietly summarize fw if female",
        'display "FEM_N=" r(N)',
        'display "FEM_SUM=" r(sum)',
        'save "ex6_out.dta", replace'
      ),
      data = "bsample1"
    )
  }

  res1 <- run_ex6()
  on.exit(unlink(res1$workdir, recursive = TRUE), add = TRUE)
  res2 <- run_ex6()
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res1$status, 0L, info = res1$output)
  expect_identical(res2$status, 0L, info = res2$output)

  # Deterministic invariants independent of PRNG draw sequence.
  expect_equal(manual_num(res1, "MALE_N"), 2392)
  expect_equal(manual_num(res1, "MALE_FW_MIN"), 0)
  expect_equal(manual_num(res1, "MALE_FW_MAX"), 0)
  expect_equal(manual_num(res1, "FEM_N"), 3418)
  expect_equal(manual_num(res1, "FEM_SUM"), 200)

  # Seed reproducibility across two independent runs with `set seed 1234`.
  d1 <- haven::read_dta(file.path(res1$workdir, "ex6_out.dta"))
  d2 <- haven::read_dta(file.path(res2$workdir, "ex6_out.dta"))
  expect_identical(as.numeric(d1$fw), as.numeric(d2$fw))

  # Manual formatting checks: missing-value message, variable label header, thousands commas.
  expect_manual_output_match(res1, "\\(5,810 missing values generated\\)")
  expect_manual_output_match(res1, "Indicator for female")
  expect_manual_output_match(res1, "0\\s+2,392\\s+[0-9,]+\\s+[0-9,]+")
  expect_manual_output_match(res1, "Total\\s+2,392\\s+3,418\\s+5,810")

  # Verify fw table sums to 200 drawn observations regardless of comma formatting.
  fw_lines <- grep("^\\s*[0-9]+\\s+0\\s+[0-9,]+\\s+[0-9,]+\\s*$", res1$lines, value = TRUE)
  expect_true(length(fw_lines) > 0L)
  fw_vals <- do.call(rbind, lapply(fw_lines, function(ln) {
    as.numeric(gsub(",", "", strsplit(trimws(ln), "\\s+")[[1]]))
  }))
  expect_equal(sum(fw_vals[, 1] * fw_vals[, 3]), 200)
})

test_that("bsample: examples 7-8 oversampling observations", {
  res <- run_manual_example(
    c(
      'use "bsample1.dta", clear',
      "set seed 1234",
      "expand 2",
      "bsample, strata(female)",
      "tabulate female",
      "quietly count if !female",
      'display "EX7_MALE=" r(N)',
      "quietly count if female",
      'display "EX7_FEM=" r(N)',
      'use "bsample1.dta", clear',
      "set seed 1234",
      "count if !female",
      "local nmale = r(N)",
      "expand 2 if female",
      "generate nsamp = cond(female,2*`nmale',`nmale')",
      "bsample nsamp, strata(female)",
      "tabulate female",
      "quietly count if !female",
      'display "EX8_MALE=" r(N)',
      "quietly count if female",
      'display "EX8_FEM=" r(N)'
    ),
    data = "bsample1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Deterministic sample counts.
  expect_equal(manual_num(res, "EX7_MALE"), 4784)
  expect_equal(manual_num(res, "EX7_FEM"), 6836)
  expect_equal(manual_num(res, "EX8_MALE"), 2392)
  expect_equal(manual_num(res, "EX8_FEM"), 4784)

  # Example 7 printed output.
  expect_manual_output_match(res, "\\(5,810 observations created\\)")
  expect_manual_output_match(res, "Male\\s+4,784\\s+41\\.17\\s+41\\.17")
  expect_manual_output_match(res, "Female\\s+6,836\\s+58\\.83\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+11,620\\s+100\\.00")

  # Example 8 printed output.
  expect_manual_output_match(res, "(?m)^\\s*2,392\\s*$")
  expect_manual_output_match(res, "\\(3,418 observations created\\)")
  expect_manual_output_match(res, "Male\\s+2,392\\s+33\\.33\\s+33\\.33")
  expect_manual_output_match(res, "Female\\s+4,784\\s+66\\.67\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+7,176\\s+100\\.00")
})

test_that("bsample: example 9 cluster tabstat, error check, and expandcl oversampling", {
  # Part 9a: tabstat x, stat(n mean) by(group)
  res_9a <- run_manual_example(
    c(
      'use "bsample2.dta", clear',
      "tabstat x, stat(n mean) by(group)"
    ),
    data = "bsample2"
  )
  on.exit(unlink(res_9a$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_9a$status, 0L, info = res_9a$output)
  expect_manual_output_match(res_9a, "Summary for variables:\\s+x")
  expect_manual_output_match(res_9a, "Group variable:\\s+group")
  expect_manual_row_approx(res_9a, "^\\s*A\\s+", c(15, -0.3073028), tol = c(0, 1e-6), label = "Ex 9a A")
  expect_manual_row_approx(res_9a, "^\\s*B\\s+", c(10, -0.00984), tol = c(0, 1e-6), label = "Ex 9a B")
  expect_manual_row_approx(res_9a, "^\\s*C\\s+", c(11, 0.0810985), tol = c(0, 1e-6), label = "Ex 9a C")
  expect_manual_row_approx(res_9a, "^\\s*D\\s+", c(11, -0.1989179), tol = c(0, 1e-6), label = "Ex 9a D")
  expect_manual_row_approx(res_9a, "^\\s*E\\s+", c(29, -0.095203), tol = c(0, 1e-6), label = "Ex 9a E")
  expect_manual_row_approx(res_9a, "^\\s*Total\\s+", c(76, -0.1153269), tol = c(0, 1e-6), label = "Ex 9a Total")

  # Part 9b: expand 3 then bsample 8, cluster(group) must fail with r(498).
  res_9b <- run_manual_example(
    c(
      'use "bsample2.dta", clear',
      "expand 3",
      "capture noisily bsample 8, cluster(group)",
      'display "RC=" _rc'
    ),
    data = "bsample2"
  )
  on.exit(unlink(res_9b$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res_9b, "\\(152 observations created\\)")
  expect_equal(manual_num(res_9b, "RC"), 498)
  expect_manual_output_match(res_9b, "resample size must not be greater than number of clusters")

  # Part 9c: expandcl 2, generate(expgroup) cluster(group) + bsample 8, cluster(expgroup) weight(fw)
  run_9c <- function() {
    run_manual_example(
      c(
        'use "bsample2.dta", clear',
        "set seed 1234",
        "expandcl 2, generate(expgroup) cluster(group)",
        "tabstat x, stat(n mean) by(expgroup)",
        "generate fw = .",
        "bsample 8, cluster(expgroup) weight(fw)",
        "tabulate fw group",
        'save "ex9c_out.dta", replace'
      ),
      data = "bsample2"
    )
  }
  res_9c1 <- run_9c()
  on.exit(unlink(res_9c1$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_9c1$status, 0L, info = res_9c1$output)
  expect_manual_output_match(res_9c1, "\\(76 observations created\\)")
  expect_manual_output_match(res_9c1, "\\(152 missing values generated\\)")
  expect_manual_output_match(res_9c1, "Total\\s+30\\s+20\\s+22\\s+22\\s+58\\s+152")

  out_path1 <- file.path(res_9c1$workdir, "ex9c_out.dta")
  expect_true(file.exists(out_path1))
  if (file.exists(out_path1)) {
    d1 <- haven::read_dta(out_path1)
    expect_equal(nrow(d1), 152)
    # Every observation in the same expanded cluster gets the same weight.
    by_exp <- split(as.numeric(d1$fw), as.numeric(d1$expgroup))
    expect_equal(length(by_exp), 10L)
    expect_true(all(vapply(by_exp, function(v) length(unique(v)) == 1L, logical(1))))
    # Exactly 8 expanded clusters drawn in total.
    expect_equal(sum(vapply(by_exp, function(v) v[1], numeric(1))), 8)

    # Reproducibility with same seed.
    res_9c2 <- run_9c()
    on.exit(unlink(res_9c2$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res_9c2$status, 0L, info = res_9c2$output)
    out_path2 <- file.path(res_9c2$workdir, "ex9c_out.dta")
    expect_true(file.exists(out_path2))
    if (file.exists(out_path2)) {
      d2 <- haven::read_dta(out_path2)
      expect_identical(as.numeric(d1$fw), as.numeric(d2$fw))
    }
  }
})

test_that("bsample: example 10 stratified oversampling of clusters", {
  run_ex10 <- function() {
    run_manual_example(
      c(
        'use "bsample2.dta", clear',
        "set seed 1234",
        "tabulate group strid",
        "expandcl 2, generate(expgroup) cluster(strid group)",
        "generate fw = .",
        "bsample 8, cluster(expgroup) str(strid) weight(fw)",
        "by strid, sort: tabulate fw group",
        'save "ex10_out.dta", replace'
      ),
      data = "bsample2"
    )
  }

  res1 <- run_ex10()
  on.exit(unlink(res1$workdir, recursive = TRUE), add = TRUE)

  # tabulate group strid runs before expandcl; verify its exact counts either way.
  expect_manual_row_approx(res1, "^\\s*A\\s+", c(7, 8, 15), tol = 0, label = "Ex 10 group A")
  expect_manual_row_approx(res1, "^\\s*B\\s+", c(5, 5, 10), tol = 0, label = "Ex 10 group B")
  expect_manual_row_approx(res1, "^\\s*C\\s+", c(5, 6, 11), tol = 0, label = "Ex 10 group C")
  expect_manual_row_approx(res1, "^\\s*D\\s+", c(5, 6, 11), tol = 0, label = "Ex 10 group D")
  expect_manual_row_approx(res1, "^\\s*E\\s+", c(14, 15, 29), tol = 0, label = "Ex 10 group E")
  expect_manual_row_approx(res1, "^\\s*Total\\s+", c(36, 40, 76), tol = 0, label = "Ex 10 Total")

  expect_identical(res1$status, 0L, info = res1$output)
  expect_manual_output_match(res1, "\\(76 observations created\\)")
  expect_manual_output_match(res1, "\\(152 missing values generated\\)")
  expect_manual_output_match(res1, "Total\\s+14\\s+10\\s+10\\s+10\\s+28\\s+72")
  expect_manual_output_match(res1, "Total\\s+16\\s+10\\s+12\\s+12\\s+30\\s+80")

  out_path1 <- file.path(res1$workdir, "ex10_out.dta")
  expect_true(file.exists(out_path1))
  if (file.exists(out_path1)) {
    d1 <- haven::read_dta(out_path1)
    expect_equal(nrow(d1), 152)
    for (s in c(1, 2)) {
      ds <- d1[as.numeric(d1$strid) == s, ]
      by_exp <- split(as.numeric(ds$fw), as.numeric(ds$expgroup))
      expect_equal(length(by_exp), 10L)
      expect_true(all(vapply(by_exp, function(v) length(unique(v)) == 1L, logical(1))))
      expect_equal(sum(vapply(by_exp, function(v) v[1], numeric(1))), 8)
    }

    # Reproducibility with same seed.
    res2 <- run_ex10()
    on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res2$status, 0L, info = res2$output)
    out_path2 <- file.path(res2$workdir, "ex10_out.dta")
    expect_true(file.exists(out_path2))
    if (file.exists(out_path2)) {
      d2 <- haven::read_dta(out_path2)
      expect_identical(as.numeric(d1$fw), as.numeric(d2$fw))
    }
  }
})
