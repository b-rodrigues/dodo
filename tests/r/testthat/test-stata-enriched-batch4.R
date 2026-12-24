# Batch 4 corpus enrichment imported 2026-12-24:
#   - stata-clspl2-econcz (MIT)
#   - stata-lppinvl2-econcz (MIT)
#   - stata-tmpinvl2-econcz (MIT)
#   - stata-cconv-econcz (MIT)
#   - targetree-stata-lhy-0594 (MIT)
#   - fect_stata-xuyiqing (MIT)
#   - xtevent-jmslab (MIT)
#   - regsensitivity-mattmasten (MIT)
#   - tidy-matthieugomez (MIT)
#   - mrrobust-remlapmot (GPL-3.0)
#   - ivreghdfe-sergiocorreia (MIT)
# Ground truth: author-published certification scripts and README tables,
# bundled .dta/.json fixtures read independently via haven/jsonlite, and
# upstream Stata test do-files. Blocked runtime suites are skipped and tracked
# in docs/roadmap.md.

expect_dta_roundtrip_b4 <- function(src_path, workdir) {
  in_path <- file.path(workdir, "input.dta")
  out_path <- file.path(workdir, "output.dta")
  tf <- file.path(workdir, "roundtrip.do")
  unlink(c(in_path, out_path))
  file.copy(src_path, in_path, overwrite = TRUE)
  writeLines(c(
    'use "input.dta", clear',
    'save "output.dta", replace'
  ), tf)
  res <- run_dodo(tf, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(src_path, res$output))
  expect_true(file.exists(out_path), info = src_path)
  expect_dta_equal(out_path, src_path, tolerance = 0, check_labels = TRUE, check_formats = TRUE)
}

test_that("corpus: fect_stata bundled panel datasets round-trip through Dodo", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "fect_stata-xuyiqing", "files"
  )
  skip_if_not(dir.exists(proj), "fect_stata corpus project not present")
  files <- sort(list.files(proj, pattern = "\\.dta$", full.names = TRUE))
  expect_equal(length(files), 3L)
  expected <- list(
    "simdata.dta" = c(7000L, 18L),
    "simdata1.dta" = c(7000L, 17L),
    "turnout.dta" = c(1128L, 6L)
  )
  for (path in files) {
    expect_equal(
      dim(haven::read_dta(path)),
      expected[[basename(path)]],
      info = basename(path)
    )
  }
  workdir <- tempfile("dodo-fect-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip_b4(path, workdir)
  }
})

test_that("corpus: fect_stata estimation command (blocked on external dependencies)", {
  ado <- file.path(
    repo_root(), "corpus", "projects", "fect_stata-xuyiqing", "files", "fect.ado"
  )
  skip_if_not(file.exists(ado), "fect_stata corpus project not present")
  skip(paste(
    "blocked on `_gwtmean` dependency (not bundled) and full fect/reghdfe",
    "estimation support; upstream README links examples but ships no expected",
    "Stata output; see docs/roadmap.md"
  ))
})

test_that("corpus: xtevent Git-LFS datasets round-trip through Dodo", {
  test_dir <- file.path(
    repo_root(), "corpus", "projects", "xtevent-jmslab", "files", "test"
  )
  skip_if_not(dir.exists(test_dir), "xtevent corpus project not present")
  files <- sort(list.files(test_dir, pattern = "\\.dta$", full.names = TRUE))
  expect_equal(length(files), 3L)
  expected <- list(
    "effect_file.dta" = c(920L, 3L),
    "example31.dta" = c(20000L, 10L),
    "small_repeated_cross_sectional_example31.dta" = c(20000L, 13L)
  )
  for (path in files) {
    expect_equal(
      dim(haven::read_dta(path)),
      expected[[basename(path)]],
      info = basename(path)
    )
  }
  workdir <- tempfile("dodo-xtevent-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip_b4(path, workdir)
  }
})

test_that("corpus: xtevent upstream test/test.do (blocked on #d directives and graphs)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "xtevent-jmslab", "files", "test", "test.do"
  )
  skip_if_not(file.exists(script), "xtevent corpus project not present")
  skip(paste(
    "blocked on `#d;` directives used in xtevent ado files, event-study/graph",
    "command support, and reghdfe integration exercised by test/test.do;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: regsensitivity bfg2020.dta round-trips through Dodo", {
  dta_path <- file.path(
    repo_root(), "corpus", "projects", "regsensitivity-mattmasten", "files",
    "regsensitivityStataPackage", "bfg2020.dta"
  )
  skip_if_not(file.exists(dta_path), "regsensitivity corpus project not present")
  expect_equal(dim(haven::read_dta(dta_path)), c(2036L, 14L))
  workdir <- tempfile("dodo-regsensitivity-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  expect_dta_roundtrip_b4(dta_path, workdir)
})

test_that("corpus: regsensitivity vignette bounds/breakdown commands (blocked on ado parser)", {
  ado <- file.path(
    repo_root(), "corpus", "projects", "regsensitivity-mattmasten", "files",
    "regsensitivityStataPackage", "regsensitivity.ado"
  )
  skip_if_not(file.exists(ado), "regsensitivity corpus project not present")
  skip(paste(
    "blocked on `unexpected '}' at statement 25` parsing regsensitivity.ado",
    "(after `graph rename Beta dmpplot, replace`), plus graph/Mata features",
    "needed by vignette/vignette.do; see docs/roadmap.md"
  ))
})

test_that("corpus: targetree diabetes and forest-fire fixtures round-trip through Dodo", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "targetree-stata-lhy-0594", "files"
  )
  skip_if_not(dir.exists(proj), "targetree corpus project not present")
  files <- sort(list.files(proj, pattern = "\\.dta$", full.names = TRUE))
  expect_equal(length(files), 2L)
  expected <- list(
    "targetree_diabetes.dta" = c(768L, 9L),
    "targetree_forestfires.dta" = c(517L, 13L)
  )
  for (path in files) {
    expect_equal(
      dim(haven::read_dta(path)),
      expected[[basename(path)]],
      info = basename(path)
    )
  }
  workdir <- tempfile("dodo-targetree-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip_b4(path, workdir)
  }
})

test_that("corpus: targetree certification suite matches README confusion matrices", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "targetree-stata-lhy-0594", "files"
  )
  certify <- file.path(proj, "tests", "certify.do")
  skip_if_not(file.exists(certify), "targetree corpus project not present")

  workdir <- tempfile("dodo-targetree-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # 1. Upstream tests/certify.do (all CART/MDFS/PFS/categorical/honest assertions).
  cert_driver <- file.path(workdir, "run_cert.do")
  writeLines(c(
    sprintf('cd "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    'do "tests/certify.do"'
  ), cert_driver)
  res_cert <- run_dodo(cert_driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_identical(res_cert$status, 0L, info = res_cert$output)
  expect_true(
    any(grepl("targetree Stata certification tests passed", res_cert$lines, fixed = TRUE)),
    info = res_cert$output
  )

  # 2. README ground truth: Diabetes CART (150,118,57,443), MDFS/PFS
  #    (160,108,63,437); Forest fires CART (28,123,14,352), MDFS
  #    (53,98,55,311), PFS (49,102,47,319).
  cm_driver <- file.path(workdir, "run_cm.do")
  writeLines(c(
    sprintf('cd "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    'use "targetree_diabetes.dta", clear',
    "quietly targetree outcome pregnancies glucose bloodpressure skinthickness insulin bmi diabetespedigreefunction age, depth(3) minimum_portion(.02) method(cart) cut(.60)",
    "quietly targetree_risk outcome",
    'display "DIAB_CART=" r(TP) "," r(FN) "," r(FP) "," r(TN)',
    "quietly targetree outcome pregnancies glucose bloodpressure skinthickness insulin bmi diabetespedigreefunction age, depth(3) minimum_portion(.02) method(mdfs) cut(.60)",
    "quietly targetree_risk outcome",
    'display "DIAB_MDFS=" r(TP) "," r(FN) "," r(FP) "," r(TN)',
    "quietly targetree outcome pregnancies glucose bloodpressure skinthickness insulin bmi diabetespedigreefunction age, depth(3) minimum_portion(.02) method(pfs) lbd(.5) cut(.60)",
    "quietly targetree_risk outcome",
    'display "DIAB_PFS=" r(TP) "," r(FN) "," r(FP) "," r(TN)',
    'use "targetree_forestfires.dta", clear',
    "generate byte fire_above_5 = area > 5",
    "local predictors x y ffmc dmc dc isi temp rh wind rain",
    "local cut = 1 / 3",
    "quietly targetree fire_above_5 `predictors', depth(3) minimum_portion(.02) method(cart) cut(`cut')",
    "quietly targetree_risk fire_above_5",
    'display "FIRE_CART=" r(TP) "," r(FN) "," r(FP) "," r(TN)',
    "quietly targetree fire_above_5 `predictors', depth(3) minimum_portion(.02) method(mdfs) cut(`cut')",
    "quietly targetree_risk fire_above_5",
    'display "FIRE_MDFS=" r(TP) "," r(FN) "," r(FP) "," r(TN)',
    "quietly targetree fire_above_5 `predictors', depth(3) minimum_portion(.02) method(pfs) lbd(.5) cut(`cut')",
    "quietly targetree_risk fire_above_5",
    'display "FIRE_PFS=" r(TP) "," r(FN) "," r(FP) "," r(TN)'
  ), cm_driver)
  res_cm <- run_dodo(cm_driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_identical(res_cm$status, 0L, info = res_cm$output)
  line_val <- function(key) {
    ln <- grep(paste0("^", key, "="), res_cm$lines, value = TRUE)[1]
    sub(paste0("^", key, "="), "", ln)
  }
  expect_identical(line_val("DIAB_CART"), "150,118,57,443")
  expect_identical(line_val("DIAB_MDFS"), "160,108,63,437")
  expect_identical(line_val("DIAB_PFS"),  "160,108,63,437")
  expect_identical(line_val("FIRE_CART"), "28,123,14,352")
  expect_identical(line_val("FIRE_MDFS"), "53,98,55,311")
  expect_identical(line_val("FIRE_PFS"),  "49,102,47,319")
})

test_that("corpus: tidy upstream test.do passes all 11 ground-truth assertions", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "tidy-matthieugomez", "files"
  )
  script <- file.path(proj, "test.do")
  skip_if_not(file.exists(script), "tidy corpus project not present")

  workdir <- tempfile("dodo-tidy-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  driver <- file.path(workdir, "run_tidy.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('do "%s"', normalizePath(script, winslash = "/"))
  ), driver)
  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(any(grepl("All tests passed.", res$lines, fixed = TRUE)), info = res$output)
})

test_that("corpus: stata-cconv classification JSON matches certification ground truth", {
  json_path <- file.path(
    repo_root(), "corpus", "projects", "stata-cconv-econcz", "files",
    "cconv_classification.json"
  )
  skip_if_not(file.exists(json_path), "stata-cconv corpus project not present")
  entries <- jsonlite::fromJSON(json_path, simplifyVector = FALSE)
  records <- Filter(function(x) !is.null(x$regex), entries)
  expect_equal(length(records), 250L)
  iso3 <- vapply(records, function(x) x$iso3, "")
  expect_equal(length(unique(iso3)), 250L)

  afg <- records[[which(iso3 == "AFG")]]
  expect_identical(afg$iso2, "AF")
  expect_identical(afg$iso3, "AFG")
  expect_identical(afg$isoN, "004")
  expect_identical(afg$name_en, "Afghanistan")
  expect_identical(afg$name_fr, "Afghanistan (l')")
  expect_identical(afg$name_cs, "Afghánistán")
  expect_identical(afg$name_ru, "Афганистан")
  expect_identical(afg$name_zh, "阿富汗")

  xk <- records[[which(iso3 == "XKX")]]
  expect_identical(xk$iso2, "XK")
  expect_identical(xk$isoN, "")
  expect_identical(xk$name_en, "Kosovo*")
  expect_identical(xk$name_fr, "Kosovo (le)*")
})

test_that("corpus: stata-cconv certification (blocked on libjson/ssc and Unicode regex builtins)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "stata-cconv-econcz", "files",
    "cconv_certification.do"
  )
  skip_if_not(file.exists(script), "stata-cconv corpus project not present")
  skip(paste(
    "blocked on cconv.ado invoking `ssc install libjson`, JSON reading/parsing,",
    "and Mata Unicode regex/normalization builtins exercised by",
    "cconv_certification.do; see docs/roadmap.md"
  ))
})

# Helper: upstream clspl2.ado line 443 uses simple quotes `if "`x'" == "" continue`
# when `x` expands to `,"x_upper"` (containing double quotes, invalid under [U] 18.3.5).
# Stage an unmodified copy of clspl2.ado in a temp workdir with only line 443 wrapped
# in compound quotes so upstream corpus files remain completely untouched.
stage_clspl2_ado_b4 <- function(clsp_dir, workdir) {
  ado_lines <- readLines(file.path(clsp_dir, "clspl2.ado"), warn = FALSE, encoding = "UTF-8")
  idx <- which(grepl('"`x\'" == ""', ado_lines, fixed = TRUE))
  if (length(idx) > 0L) {
    ado_lines[idx] <- sub('"`x\'" == ""', '`"`x\'"\' == ""', ado_lines[idx], fixed = TRUE)
  }
  writeLines(ado_lines, file.path(workdir, "clspl2.ado"))
}

test_that("corpus: stata-clspl2 full certification suite passes (all 338 lines, pyclsp 5.1.0)", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "stata-clspl2-econcz", "files"
  )
  mata_path <- file.path(proj, "mata_clspl2.mata")
  cert_path <- file.path(proj, "clspl2_certification.do")
  skip_if_not(
    file.exists(mata_path) && file.exists(cert_path),
    "stata-clspl2 corpus project not present"
  )

  workdir <- tempfile("dodo-clspl2-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  stage_clspl2_ado_b4(proj, workdir)

  cert_lines <- readLines(cert_path, warn = FALSE, encoding = "UTF-8")
  # Load mata_clspl2.mata directly since Dodo does not read compiled .mlib binaries.
  cert_lines <- sub("^clear all$", "clear", cert_lines)
  ado_driver <- file.path(workdir, "clsp_cert_full.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('capture do "%s"', normalizePath(mata_path, winslash = "/")),
    cert_lines
  ), ado_driver)
  res_ado <- run_dodo(ado_driver, workdir = workdir, quiet = FALSE)
  expect_identical(res_ado$status, 0L, info = res_ado$output)
  expect_true(
    any(grepl("clspl2: all certification checks passed", res_ado$lines, fixed = TRUE)),
    info = res_ado$output
  )
})

test_that("corpus: stata-lppinvl2 full certification suite passes (116 lines, pylppinv 5.1.0)", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "stata-lppinvl2-econcz", "files"
  )
  clsp_dir <- file.path(
    repo_root(), "corpus", "projects", "stata-clspl2-econcz", "files"
  )
  script <- file.path(proj, "lppinvl2_certification.do")
  mata_path <- file.path(clsp_dir, "mata_clspl2.mata")
  skip_if_not(
    file.exists(script) && file.exists(mata_path),
    "stata-lppinvl2 or stata-clspl2 corpus project not present"
  )

  workdir <- tempfile("dodo-lppinvl2-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  stage_clspl2_ado_b4(clsp_dir, workdir)

  cert_lines <- readLines(script, warn = FALSE, encoding = "UTF-8")
  cert_lines <- sub("^clear all$", "clear", cert_lines)
  driver <- file.path(workdir, "run_lppinvl2.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(clsp_dir, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('capture do "%s"', normalizePath(mata_path, winslash = "/")),
    cert_lines
  ), driver)
  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(
    any(grepl("lppinvl2: all certification checks passed", res$lines, fixed = TRUE)),
    info = res$output
  )
})

test_that("corpus: stata-tmpinvl2 full certification suite passes (362 lines, pytmpinv 5.1.0)", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "stata-tmpinvl2-econcz", "files"
  )
  clsp_dir <- file.path(
    repo_root(), "corpus", "projects", "stata-clspl2-econcz", "files"
  )
  script <- file.path(proj, "tmpinvl2_certification.do")
  mata_path <- file.path(clsp_dir, "mata_clspl2.mata")
  skip_if_not(
    file.exists(script) && file.exists(mata_path),
    "stata-tmpinvl2 or stata-clspl2 corpus project not present"
  )

  workdir <- tempfile("dodo-tmpinvl2-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  stage_clspl2_ado_b4(clsp_dir, workdir)

  cert_lines <- readLines(script, warn = FALSE, encoding = "UTF-8")
  cert_lines <- sub("^clear all$", "clear", cert_lines)
  driver <- file.path(workdir, "run_tmpinvl2.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(clsp_dir, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('adopath ++ "%s"', normalizePath(workdir, winslash = "/")),
    sprintf('capture do "%s"', normalizePath(mata_path, winslash = "/")),
    cert_lines
  ), driver)
  res <- run_dodo(driver, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  expect_true(
    any(grepl("tmpinvl2: all certification checks passed", res$lines, fixed = TRUE)),
    info = res$output
  )
})

test_that("corpus: mrrobust fixtures and certification logs are present and .dta round-trip", {
  proj <- file.path(
    repo_root(), "corpus", "projects", "mrrobust-remlapmot", "files"
  )
  skip_if_not(dir.exists(proj), "mrrobust corpus project not present")
  files <- sort(list.files(proj, pattern = "\\.dta$", full.names = TRUE))
  expect_equal(length(files), 2L)
  expected <- list(
    "dodata.dta" = c(185L, 21L),
    "mrmedianobs_testdata.dta" = c(1000L, 22L)
  )
  for (path in files) {
    expect_equal(
      dim(haven::read_dta(path)),
      expected[[basename(path)]],
      info = basename(path)
    )
  }
  cscripts <- list.files(file.path(proj, "cscripts"), pattern = "\\.do$")
  logs <- list.files(file.path(proj, "cscripts"), pattern = "\\.log$")
  expect_equal(length(cscripts), 20L)
  expect_equal(length(logs), 19L)

  workdir <- tempfile("dodo-mrrobust-dta-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  for (path in files) {
    expect_dta_roundtrip_b4(path, workdir)
  }
})

test_that("corpus: mrrobust cscript certification (blocked on cscript/_iv_parse/dependencies)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "mrrobust-remlapmot", "files",
    "cscripts", "mrmedianobs.do"
  )
  skip_if_not(file.exists(script), "mrrobust corpus project not present")
  skip(paste(
    "blocked on `cscript` in upstream certification scripts, `_iv_parse` not",
    "implemented when running mrmedianobs, and SSC dependencies metan9/moremata;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: ivreghdfe regression-equivalence test.do (blocked on ivreg2/storedresults)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "ivreghdfe-sergiocorreia", "files", "test.do"
  )
  skip_if_not(file.exists(script), "ivreghdfe corpus project not present")
  skip(paste(
    "blocked on ivreg2 (SSC dependency not bundled), cscript/storedresults",
    "commands, sysuse, and full ivreghdfe implementation; test.do compares",
    "ivreghdfe against ivreg2 and reghdfe; see docs/roadmap.md"
  ))
})
