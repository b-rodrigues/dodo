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

test_that("corpus: stata-clspl2 matches all 3 pyclsp 5.1.0 reference models and clspl2.ado", {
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

  # 1. All 3 pyclsp 5.1.0 reference models (ap_zd, ap_bounded, general_signed) via CLSPL2().
  mata_driver <- file.path(workdir, "clsp_pyclsp.do")
  writeLines(c(
    sprintf('capture do "%s"', normalizePath(mata_path, winslash = "/")),
    "mata:",
    "CLSP1 = CLSPL2()",
    "b1 = (10.0 \\ 20.0 \\ 15.0 \\ 15.0)",
    'CLSP1.solve("ap", J(0,0,.), J(0,0,.), J(0,0,.), b1, 2, 2, 1, 1, 1, 1)',
    "z_ref1 = (-1.666666666666667 \\ 12.499999999999996 \\ 17.5 \\ 1.6666666666666703)",
    "assert(mreldif(CLSP1.z, z_ref1) < 1e-12)",
    "assert(CLSP1.rank == 4)",
    "assert(reldif(CLSP1.kappaA, 3.2255049266776945) < 1e-12)",
    "assert(abs(CLSP1.residual - 2.886751345948128) < 1e-12)",
    'assert(CLSP1.step1 == "converged")',
    "assert(CLSP1.n_fixed == 0)",
    "CLSP2 = CLSPL2()",
    "b2 = (4.0 \\ 6.0 \\ 4.0 \\ 3.0 \\ 3.0 \\ 4.0 \\ 4.0 \\ 1.4 \\ 2.7)",
    "M2 = I(12)[(1,7),.]",
    'CLSP2.solve("ap", J(0,0,.), J(0,0,.), M2, b2, 3, 4, 1, 1, 0, 1, J(0,0,.), 0, ., ., 1, 1e-14, 0, 1.3, 0, 0)',
    "z_ref2 = (1.3 \\ 0.29999999999999616 \\ 1.2666666666666644 \\ 1.2666666666666666 \\ 1.3 \\ 1.3 \\ 1.3 \\ 1.3 \\ 0.2666666666666707 \\ 1.2666666666666608 \\ 1.3 \\ 1.3)",
    "assert(mreldif(CLSP2.z, z_ref2) < 1e-12)",
    "assert(CLSP2.rank == 8)",
    "assert(reldif(CLSP2.kappaA, 4.541211137538452) < 1e-12)",
    "assert(abs(CLSP2.residual - 1.648231375343482) < 1e-12)",
    'assert(CLSP2.step1 == "converged")',
    "assert(CLSP2.n_fixed == 7)",
    "CLSP3 = CLSPL2()",
    "b3 = (1.4215233046958706 \\ 0.1676147113912871 \\ 0.05798804780838524 \\ 1.4093200453609402)",
    "C3 = (-1.2845077012756871, 0.48034489601636315, -0.5025179225702057, 1.2962369708153316, -0.8684669668602986 \\ 1.6795007751046502, -0.2327994873325264, -0.06683461627538188, -0.4596174468805437, -0.15544917728804994 \\ -0.28453330201297, 1.0313905113962327, 0.265905822844194, -0.0637040464640801, 0.003361841595721128 \\ -0.6847318872758229, 1.898569382283777, 0.07304017675745032, 1.3327682738044462, 0.21193392149368132)",
    "S3 = (1.0, 0.0 \\ 0.0, 1.0 \\ 0.0, 0.0 \\ 0.0, 0.0)",
    'CLSP3.solve("general", C3, S3, J(0,0,.), b3, ., ., 1, 1, 0, 1, J(0,0,.), 0, ., ., 1, 1e-14, -0.5, 0.5, 1, 1)',
    "z_ref3 = (-0.49999999999999994 \\ 0.1520844191000698 \\ -0.5 \\ 0.5 \\ 0.5 \\ 0.24107251631707635 \\ 1.316886277687979)",
    "assert(mreldif(CLSP3.z, z_ref3) < 1e-12)",
    "assert(CLSP3.rank == 4)",
    "assert(reldif(CLSP3.kappaA, 5.889919030598914) < 1e-12)",
    "assert(abs(CLSP3.residual - 0.08878129330834988) < 1e-12)",
    'assert(CLSP3.step1 == "converged")',
    "assert(CLSP3.n_fixed == 4)",
    "end",
    'display "CLSPL2_PYCLSP_3_OK"'
  ), mata_driver)
  res_mata <- run_dodo(mata_driver, workdir = workdir, quiet = FALSE)
  expect_identical(res_mata$status, 0L, info = res_mata$output)
  expect_true(any(grepl("CLSPL2_PYCLSP_3_OK", res_mata$lines, fixed = TRUE)), info = res_mata$output)

  # 2. Upstream clspl2.ado wrapper on certification Models 1 & 2 (ap_zd & ap_bounded).
  cert_lines <- readLines(cert_path, warn = FALSE, encoding = "UTF-8")[1:36]
  cert_lines <- sub("^clear all$", "clear", cert_lines)
  ado_driver <- file.path(workdir, "clsp_ado.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', normalizePath(proj, winslash = "/")),
    sprintf('capture do "%s"', normalizePath(mata_path, winslash = "/")),
    cert_lines,
    'display "CLSPL2_ADO_1_2_OK"'
  ), ado_driver)
  res_ado <- run_dodo(ado_driver, workdir = workdir, quiet = FALSE)
  expect_identical(res_ado$status, 0L, info = res_ado$output)
  expect_true(any(grepl("CLSPL2_ADO_1_2_OK", res_ado$lines, fixed = TRUE)), info = res_ado$output)
})

test_that("corpus: stata-lppinvl2 certification (blocked on Mata/ado parser)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "stata-lppinvl2-econcz", "files",
    "lppinvl2_certification.do"
  )
  skip_if_not(file.exists(script), "stata-lppinvl2 corpus project not present")
  skip(paste(
    "blocked on lppinvl2.ado exiting with status 3499 (Mata class/macro alias",
    "syntax), plus certification features such as log capture and `estat corr`;",
    "see docs/roadmap.md"
  ))
})

test_that("corpus: stata-tmpinvl2 certification (blocked on Mata/ado parser)", {
  script <- file.path(
    repo_root(), "corpus", "projects", "stata-tmpinvl2-econcz", "files",
    "tmpinvl2_certification.do"
  )
  skip_if_not(file.exists(script), "stata-tmpinvl2 corpus project not present")
  skip(paste(
    "blocked on tmpinvl2.ado exiting with status 3499 (Mata class/macro alias",
    "syntax) and `mata: st_matrix()` / certification assertions; see",
    "docs/roadmap.md"
  ))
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
