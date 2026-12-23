# Oracle tests for GitHub Issues #2, #3, #4 and corpus project worldbank-lfs-dsanchezp18
# Ground truth: Stata 18 MP (Windows) outputs from dsanchezp18 gist committed in
# corpus/projects/worldbank-lfs-dsanchezp18/files/

test_that("Issue #2: regress vce(hc3) and vce(hc2) match Stata 18 MP to 12+ digits", {
  do_code <- '
    clear
    input y x
    1 1
    3 2
    2 3
    5 4
    4 5
    8 6
    end
    regress y x, vce(hc3)
    display "B3X=" _b[x] " B3C=" _b[_cons]
    display "SE3X=" _se[x] " SE3C=" _se[_cons]
    display "VCE3=" e(vce) " TYPE3=" e(vcetype)
    regress y x, vce(hc2)
    display "SE2X=" _se[x] " SE2C=" _se[_cons]
    display "VCE2=" e(vce) " TYPE2=" e(vcetype)
  '
  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  grab_num <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=[-0-9.eE+]+"), out))
    as.numeric(sub(paste0(key, "="), "", m))
  }

  expect_equal(grab_num("B3X"), 1.17142857142857, tolerance = 1e-10)
  expect_equal(grab_num("B3C"), -0.26666666666667, tolerance = 1e-10)
  expect_equal(grab_num("SE3X"), 0.437174604292545, tolerance = 1e-12)
  expect_equal(grab_num("SE3C"), 1.183578135292057, tolerance = 1e-12)
  expect_equal(grab_num("SE2X"), 0.3213075472445065, tolerance = 1e-12)
  expect_equal(grab_num("SE2C"), 0.9113931176081268, tolerance = 1e-12)
  expect_true(grepl("VCE3=hc3 TYPE3=Robust HC3", out, fixed = TRUE))
  expect_true(grepl("VCE2=hc2 TYPE2=Robust HC2", out, fixed = TRUE))
})

test_that("Issue #3: date(), mofd(), dofm() match Stata 18 MP and display errors on unknown functions", {
  do_code <- '
    clear
    set obs 1
    gen d1 = date("2024-03-15", "YMD")
    gen m1 = mofd(d1)
    gen d2 = dofm(m1)
    gen bad = date("not a date", "YMD")
    display "D1=" date("2024-03-15", "YMD")
    display "M1=" mofd(date("2024-03-15", "YMD"))
    display "D2=" dofm(770)
    display "BAD=" date("not a date", "YMD")
    display "GD1=" d1[1] " GM1=" m1[1] " GD2=" d2[1] " GBAD=" bad[1]
  '
  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  expect_true(grepl("D1=23450", out, fixed = TRUE))
  expect_true(grepl("M1=770", out, fixed = TRUE))
  expect_true(grepl("D2=23436", out, fixed = TRUE))
  expect_true(grepl("BAD=.", out, fixed = TRUE))
  expect_true(grepl("GD1=23450 GM1=770 GD2=23436 GBAD=.", out, fixed = TRUE))

  # Unknown function in display must fail (not silently print arguments)
  tf_bad <- tempfile(fileext = ".do")
  on.exit(unlink(tf_bad), add = TRUE)
  writeLines('display unknownfunc("2024-03-15", "YMD")', tf_bad)
  res_bad <- run_dodo(tf_bad, tempdir(), quiet = FALSE)
  expect_true(res_bad$status != 0L)
  expect_true(grepl("is not supported", paste(res_bad$output, collapse = "\n"), fixed = TRUE))
})

test_that("Issue #4: etable exports valid .xlsx workbooks and rejects unsupported binary extensions", {
  out_dir <- tempfile("etable_xlsx_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  xlsx_path <- file.path(out_dir, "table.xlsx")

  do_code <- sprintf('
    clear
    input y x
    1 1
    3 2
    2 3
    5 4
    4 5
    8 6
    end
    regress y x, vce(hc3)
    estimates store m1
    etable, estimates(m1) mstat(N) mstat(r2) showstars showstarsnote title("Test") export("%s", replace)
    import excel "%s", clear
    display "XROWS=" _N " XCOLS=" c(k)
  ', xlsx_path, xlsx_path)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, out_dir, quiet = FALSE)
  expect_equal(res$status, 0L)
  expect_true(file.exists(xlsx_path))

  # Verify genuine ZIP/OpenXML .xlsx magic bytes ("PK")
  magic <- readBin(xlsx_path, what = "raw", n = 4)
  expect_equal(as.integer(magic[1:2]), c(0x50L, 0x4bL))

  # Unsupported binary extension must error cleanly
  tf_pdf <- tempfile(fileext = ".do")
  on.exit(unlink(tf_pdf), add = TRUE)
  writeLines(sprintf('
    clear
    input y x
    1 1
    3 2
    2 3
    end
    regress y x
    estimates store m1
    etable, estimates(m1) export("%s", replace)
  ', file.path(out_dir, "table.pdf")), tf_pdf)
  res_pdf <- run_dodo(tf_pdf, out_dir, quiet = FALSE)
  expect_true(res_pdf$status != 0L)
})

test_that("Corpus worldbank-lfs-dsanchezp18: 01_corruption_worldbank & 02_lfs_maplestats match Stata 18 MP .dta outputs", {
  proj_dir <- file.path(repo_root(), "corpus", "projects", "worldbank-lfs-dsanchezp18", "files")
  skip_if_not(dir.exists(proj_dir), "worldbank-lfs-dsanchezp18 corpus not present")

  tmp_dir <- tempfile("wb_lfs_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  file.copy(file.path(proj_dir, "worldbank_2018.csv"), tmp_dir)
  file.copy(file.path(proj_dir, "corruption_final.csv"), tmp_dir)
  file.copy(file.path(proj_dir, "lfs_rates.csv"), tmp_dir)

  # Part 1: 01_corruption_worldbank pipeline (starting from saved worldbank_2018.csv)
  do_wb <- file.path(tmp_dir, "run_wb.do")
  writeLines(c(
    'import delimited "worldbank_2018.csv", clear varnames(1)',
    'tempfile worldbank',
    'save "`worldbank\'"',
    'import delimited "corruption_final.csv", clear varnames(1)',
    'keep code country region cpi reg govexp scandinavia pres agedem prot col_uk legint',
    'merge 1:1 code using "`worldbank\'", keep(master match)',
    'drop _merge',
    'generate lgdp_pc = ln(gdp_pc)',
    'generate lpop = ln(pop)',
    'save "out_corruption_worldbank.dta", replace',
    'local controls "scandinavia agedem prot col_uk lgdp_pc reg govexp lpop nat"',
    'regress cpi scandinavia, vce(hc3)',
    'estimates store m1',
    'regress cpi `controls\' legint, vce(hc3)',
    'estimates store m10',
    'regress cci `controls\' legint oil min, vce(hc3)',
    'estimates store m14',
    'etable, estimates(m1 m10) mstat(N) mstat(r2) showstars showstarsnote title("Dependent variable: CPI") export("out_cpi.xlsx", replace)',
    'etable, estimates(m14) mstat(N) mstat(r2) showstars showstarsnote title("Dependent variable: CCI") export("out_cci.xlsx", replace)'
  ), do_wb)

  res_wb <- run_dodo(do_wb, tmp_dir, quiet = FALSE)
  expect_equal(res_wb$status, 0L)
  expect_true(file.exists(file.path(tmp_dir, "out_corruption_worldbank.dta")))
  expect_true(file.exists(file.path(tmp_dir, "out_cpi.xlsx")))
  expect_true(file.exists(file.path(tmp_dir, "out_cci.xlsx")))

  # Compare generated corruption_worldbank.dta against Stata 18 MP ground truth (sorted by code)
  expected_wb <- haven::read_dta(file.path(proj_dir, "corruption_worldbank.dta"))
  actual_wb <- haven::read_dta(file.path(tmp_dir, "out_corruption_worldbank.dta"))
  expected_wb <- expected_wb[order(expected_wb$code), ]
  actual_wb <- actual_wb[order(actual_wb$code), ]
  expect_equal(nrow(actual_wb), nrow(expected_wb))
  expect_equal(sort(names(actual_wb)), sort(names(expected_wb)))
  expect_equal(as.character(actual_wb$code), as.character(expected_wb$code))
  expect_equal(as.numeric(actual_wb$lgdp_pc), as.numeric(expected_wb$lgdp_pc), tolerance = 1e-5)
  expect_equal(as.numeric(actual_wb$lpop), as.numeric(expected_wb$lpop), tolerance = 1e-5)

  # Verify both etable .xlsx exports are valid ZIP/OpenXML workbooks
  for (xf in c("out_cpi.xlsx", "out_cci.xlsx")) {
    magic <- readBin(file.path(tmp_dir, xf), what = "raw", n = 4)
    expect_equal(as.integer(magic[1:2]), c(0x50L, 0x4bL))
  }

  # Part 2: 02_lfs_maplestats pipeline (from saved lfs_rates.csv)
  do_lfs <- file.path(tmp_dir, "run_lfs.do")
  writeLines(c(
    'import delimited "lfs_rates.csv", clear varnames(1)',
    'generate month = mofd(date(refper, "YMD"))',
    'format month %tm',
    'keep if month >= tm(2019m1)',
    'drop refper',
    'summarize month',
    'local last = r(max)',
    'preserve',
    'bysort geography indicator: egen avg_2019 = mean(cond(year(dofm(month)) == 2019, value, .))',
    'bysort geography indicator: egen avg_last12 = mean(cond(month > `last\' - 12, value, .))',
    'keep if month == `last\'',
    'rename value latest',
    'generate change_pp = avg_last12 - avg_2019',
    'order indicator geography avg_2019 avg_last12 change_pp latest month',
    'sort indicator geography',
    'export excel using "out_lfs_summary.xlsx", firstrow(variables) replace',
    'restore',
    'reshape wide value, i(geography month) j(indicator) string',
    'rename valueunemployment unemployment',
    'rename valueparticipation participation',
    'rename valueemployment employment',
    'save "out_lfs_rates.dta", replace'
  ), do_lfs)

  res_lfs <- run_dodo(do_lfs, tmp_dir, quiet = FALSE)
  expect_equal(res_lfs$status, 0L)
  expect_true(file.exists(file.path(tmp_dir, "out_lfs_rates.dta")))
  expect_true(file.exists(file.path(tmp_dir, "out_lfs_summary.xlsx")))

  # Compare generated lfs_rates.dta against Stata 18 MP ground truth
  expected_lfs <- haven::read_dta(file.path(proj_dir, "lfs_rates.dta"))
  actual_lfs <- haven::read_dta(file.path(tmp_dir, "out_lfs_rates.dta"))
  expect_equal(nrow(actual_lfs), nrow(expected_lfs))
  expect_equal(as.character(actual_lfs$geography), as.character(expected_lfs$geography))
  expect_equal(as.numeric(actual_lfs$month), as.numeric(expected_lfs$month))
  expect_equal(as.numeric(actual_lfs$unemployment), as.numeric(expected_lfs$unemployment), tolerance = 1e-6)
  expect_equal(as.numeric(actual_lfs$participation), as.numeric(expected_lfs$participation), tolerance = 1e-6)
  expect_equal(as.numeric(actual_lfs$employment), as.numeric(expected_lfs$employment), tolerance = 1e-6)

  # Verify export excel .xlsx workbook
  magic_lfs <- readBin(file.path(tmp_dir, "out_lfs_summary.xlsx"), what = "raw", n = 4)
  expect_equal(as.integer(magic_lfs[1:2]), c(0x50L, 0x4bL))
})

test_that("Issue #6: estat hettest supports rhs and iid and matches Stata 18 MP", {
  out_dir <- tempfile("issue6_hettest_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    "clear",
    "input y x1 x2",
    "1 1 2", "3 2 1", "2 3 5", "5 4 3", "4 5 9", "8 6 4", "7 7 8", "12 8 6",
    "end",
    "regress y x1 x2",
    "estat hettest",
    'display "DEF_DF=" r(df) " DEF_CHI2=" %12.7f r(chi2) " DEF_P=" %12.7f r(p)',
    "estat hettest, rhs iid",
    'display "RHS_DF=" r(df) " RHS_CHI2=" %12.7f r(chi2) " RHS_P=" %12.7f r(p)',
    "capture estat hettest, unknownopt",
    'display "BAD_RC=" _rc'
  ), tf)
  res <- run_dodo(tf, out_dir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  num <- function(key) as.numeric(sub(paste0(".*", key, "=\\s*([-0-9.]+).*"), "\\1", regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.]+"), out))))

  expect_equal(num("DEF_DF"), 1)
  expect_equal(num("DEF_CHI2"), 2.3896176, tolerance = 1e-5)
  expect_equal(num("DEF_P"), 0.1221435, tolerance = 1e-5)
  expect_equal(num("RHS_DF"), 2)
  expect_equal(num("RHS_CHI2"), 4.9451568, tolerance = 1e-5)
  expect_equal(num("RHS_P"), 0.08436705, tolerance = 1e-5)
  expect_true(grepl("BAD_RC=198", out, fixed = TRUE))
})

test_that("Issue #7: etable, showstars uses Stata 18 two-level default and prints showstarsnote", {
  out_dir <- tempfile("issue7_stars_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    "clear",
    "input y x1 x2",
    "1 1 2", "3 2 1", "2 3 5", "5 4 3", "4 5 9", "8 6 4", "7 7 8", "12 8 6",
    "end",
    "regress y x1 x2",
    "estimates store m1",
    "etable, estimates(m1) showstars showstarsnote"
  ), tf)
  res <- run_dodo(tf, out_dir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  expect_true(grepl("1.8430**", out, fixed = TRUE))
  expect_true(grepl("-0.6184**", out, fixed = TRUE))
  expect_false(grepl("***", out, fixed = TRUE))
  expect_true(grepl("** p<.01, * p<.05", out, fixed = TRUE))
  expect_false(grepl("* p<.1", out, fixed = TRUE))
})
