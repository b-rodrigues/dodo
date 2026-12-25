# Wave 23: Real Stata-log & Mata-certification verified corpus projects
# - metan-ucl (GPL-3.0): 20-study Mantel-Haenszel OR meta-analysis vs Stata 2024 log
# - keisukekondokk-moransi (MIT): Global & Local Moran's I vs Stata 19 log
# - shngli-stata-econometrics (GPL-3.0): r2exercise, section4, Section 9 vs Stata 13/14 logs
# - bbachilles-dwlsmv (GPL-3.0): WLSMV Mata asymptotic/bread diagnostics vs R lavaan

test_that("metan-ucl matches Stata 2024 metan_test_12Jul2024_log3.smcl", {
  skip_if_not(dir.exists(file.path(repo_root(), "corpus/projects/metan-ucl/files/src")))
  tmp <- tempfile("dodo-metan-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_metan.do")
  writeLines(c(
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/metan-ucl/files/src")),
    sprintf('use "%s", clear', file.path(repo_root(), "corpus/projects/metan-ucl/files/src/metan_example_data.dta")),
    "metan tdeath tnodeath cdeath cnodeath, label(namevar=id, yearid=year) or nograph",
    'display "METAN_OR=" %12.8f r(OR)',
    'display "METAN_LCI=" %12.8f r(ci_low)',
    'display "METAN_UCI=" %12.8f r(ci_upp)',
    'display "METAN_Z=" %12.8f r(z)',
    'display "METAN_PZ=" %12.8f r(p_z)',
    'display "METAN_Q=" %12.8f r(Q)',
    'display "METAN_DF=" %12.0f r(df)',
    'display "METAN_PQ=" %12.8f r(p_het)',
    'display "METAN_H=" %12.8f r(H)',
    'display "METAN_ISQ=" %12.8f r(Isq)'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- paste(res$output, collapse = "\n")
  extract_num <- function(key) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", key), out))
    as.numeric(sub(sprintf("^%s=\\s*", key), "", m))
  }
  expect_equal(res$status, 0L)
  expect_equal(round(extract_num("METAN_OR"), 3), 1.059)
  expect_equal(round(extract_num("METAN_LCI"), 3), 0.922)
  expect_equal(round(extract_num("METAN_UCI"), 3), 1.216)
  expect_equal(round(extract_num("METAN_Z"), 3), 0.811)
  expect_equal(round(extract_num("METAN_PZ"), 3), 0.418)
  expect_equal(round(extract_num("METAN_Q"), 2), 32.69)
  expect_equal(extract_num("METAN_DF"), 19)
  expect_equal(round(extract_num("METAN_PQ"), 3), 0.026)
  expect_equal(round(extract_num("METAN_H"), 3), 1.312)
  expect_equal(round(extract_num("METAN_ISQ"), 1), 41.9)
  expect_true(grepl("1\\.000\\s+1\\.684", out))
  expect_true(grepl("0\\.0%\\s+64\\.7%", out))
})

test_that("keisukekondokk-moransi matches Stata 19 LOG_moransi_columbus.log", {
  skip_if_not(dir.exists(file.path(repo_root(), "corpus/projects/keisukekondokk-moransi/files/demo/columbus")))
  tmp <- tempfile("dodo-moransi-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_moransi.do")
  writeLines(c(
    sprintf('adopath + "%s"', file.path(repo_root(), "corpus/projects/keisukekondokk-moransi/files/ado")),
    sprintf('import excel "%s", sheet("columbus") firstrow clear',
            file.path(repo_root(), "corpus/projects/keisukekondokk-moransi/files/demo/columbus/data/columbus.xlsx")),
    "egen std_CRIME = std(CRIME)",
    "moransi std_CRIME, lon(x_cntrd) lat(y_cntrd) swm(pow 8) dist(.) dunit(km)",
    'display "MORAN_N=" %12.0f r(N)',
    'display "MORAN_I=" %12.8f r(I)',
    'display "MORAN_EI=" %12.8f r(EI)',
    'display "MORAN_SE=" %12.8f r(seI)',
    'display "MORAN_Z=" %12.8f r(zI)',
    'display "MORAN_P=" %12.8f r(pI)'
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- paste(res$output, collapse = "\n")
  extract_num <- function(key) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", key), out))
    as.numeric(sub(sprintf("^%s=\\s*", key), "", m))
  }
  expect_equal(res$status, 0L)
  expect_equal(extract_num("MORAN_N"), 49)
  expect_equal(round(extract_num("MORAN_I"), 5), 0.60778)
  expect_equal(round(extract_num("MORAN_EI"), 5), -0.02083)
  expect_equal(round(extract_num("MORAN_SE"), 5), 0.14795)
  expect_equal(round(extract_num("MORAN_Z"), 5), 4.24873)
  expect_equal(round(extract_num("MORAN_P"), 5), 0.00002)
})

test_that("shngli-stata-econometrics matches Stata logs and robust Wald F-stats", {
  disc <- file.path(repo_root(), "corpus/projects/shngli-stata-econometrics/files/Discussion")
  skip_if_not(dir.exists(disc))
  tmp <- tempfile("dodo-shngli-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_shngli.do")
  writeLines(c(
    sprintf('use "%s", clear', file.path(disc, "earnings.dta")),
    "reg hrlyearn educ, r",
    'display "R2EX_B=" %12.6f _b[educ]',
    'display "R2EX_SE=" %12.7f _se[educ]',
    'display "R2EX_F=" %12.4f e(F)',
    'display "R2EX_R2=" %12.4f e(r2)',
    sprintf('use "%s", clear', file.path(disc, "unions.dta")),
    "reg union empsize, r",
    'display "S4_B=" %12.7f _b[empsize]',
    'display "S4_F=" %12.4f e(F)',
    'display "S4_R2=" %12.4f e(r2)',
    sprintf('use "%s", clear', file.path(disc, "teacher_ratings.dta")),
    "gen beauty_2 = beauty * beauty",
    "reg course_eval beauty, r",
    "estimates store m1",
    "reg course_eval beauty age, r",
    "estimates store m2",
    "reg course_eval beauty beauty_2, r",
    "estimates store m3",
    "estimates replay m1"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- paste(res$output, collapse = "\n")
  extract_num <- function(key) {
    m <- regmatches(out, regexpr(sprintf("%s=\\s*[-0-9.eE+]+", key), out))
    as.numeric(sub(sprintf("^%s=\\s*", key), "", m))
  }
  expect_equal(res$status, 0L)
  expect_equal(round(extract_num("R2EX_B"), 6), 1.466925)
  expect_equal(round(extract_num("R2EX_SE"), 6), 0.071942)
  expect_equal(round(extract_num("R2EX_F"), 2), 415.76)
  expect_equal(round(extract_num("R2EX_R2"), 4), 0.1304)
  expect_equal(round(extract_num("S4_B"), 7), 0.0001420)
  expect_equal(round(extract_num("S4_F"), 2), 52.79)
  expect_equal(round(extract_num("S4_R2"), 4), 0.0427)
  expect_true(grepl("Model m1", out))
})

test_that("bbachilles-dwlsmv Mata asymptotic and bread unit suites pass", {
  dwl <- file.path(repo_root(), "corpus/projects/bbachilles-dwlsmv/files")
  skip_if_not(dir.exists(dwl))
  tmp <- tempfile("dodo-dwlsmv-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "run_dwlsmv.do")
  writeLines(c(
    sprintf('cd "%s"', dwl),
    sprintf('adopath + "%s"', file.path(dwl, "dist")),
    "do tests/unit/test_asym.do",
    "do tests/unit/test_breaddiag.do"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, ignore_cd = FALSE, quiet = FALSE)
  out <- paste(res$output, collapse = "\n")
  expect_equal(res$status, 0L)
  expect_true(grepl("test_asym: 0 failure\\(s\\)", out))
  expect_true(grepl("test_breaddiag: 0 failure\\(s\\)", out))
})
