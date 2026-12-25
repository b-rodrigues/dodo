# Wave 19: end-to-end verification of 5 open-licensed econometric packages and
# empirical workflow projects — juksentang-preleveldose, mrrobust-remlapmot,
# bbieri-stataprojecttemplate, reifjulian-my-project, and renacorza-stata —
# verified against bundled Stata 18/19.5 logs, LaTeX tables, Python/NumPy
# assertion suites, and cleaned .dta ground truth.

w19_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

test_that("wave19: juksentang-preleveldose passes Stata 18 reference, Fieller, boundary, collection, and diagnostic test suites", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "juksentang-preleveldose", "files")
  skip_if_not(dir.exists(pkg), "juksentang-preleveldose not present")

  workdir <- tempfile("dodo-w19-pld-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)

  # Run unmodified bundled test suites (including 533-line Python/NumPy template_assertions.do
  # and reference_assertions.do at 1e-9 / 1e-12 precision)
  suites <- c(
    "tests/reference_assertions.do",
    "tests/template_assertions.do",
    "tests/boundaries.do",
    "tests/collections.do",
    "tests/consistency.do",
    "tests/diagnostics.do"
  )
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    'adopath ++ "."',
    vapply(suites, function(s) sprintf('do "%s"', s), character(1)),
    'display "ALL_PLD_PASS=1"'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_equal(w19_grab(res$lines, "ALL_PLD_PASS"), 1)
})

test_that("wave19: mrrobust-remlapmot matches StataNow/MP 19.5 cscripts logs across mrivests, mregger, and mrmedian", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "mrrobust-remlapmot", "files")
  mm <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  skip_if_not(dir.exists(pkg) && dir.exists(mm), "mrrobust-remlapmot or moremata not present")

  workdir <- tempfile("dodo-w19-mrrobust-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('run "%s"', file.path(mm, "mm_which.mata")),
    sprintf('run "%s"', file.path(mm, "_mm_colrunsum10.mata")),
    sprintf('run "%s"', file.path(mm, "mm_colrunsum.mata")),
    sprintf('run "%s"', file.path(mm, "mm_quantile.mata")),
    sprintf('use "%s", clear', file.path(pkg, "dodata.dta")),
    "gen byte sel1 = (ldlcp2 < 1e-8)",
    # 1. mrivests
    "mrivests chdbeta chdse ldlcbeta ldlcse if sel1==1, generate(ivest ivse)",
    'display "IV1=" ivest[1]',
    'display "IVSE1=" ivse[1]',
    'display "IV184=" ivest[184]',
    'display "IVSE184=" ivse[184]',
    # 2. mregger, ivw
    "mregger chdbeta ldlcbeta [aw=1/(chdse^2)] if sel1==1, ivw",
    'display "IVW_B=" _b[ldlcbeta]',
    'display "IVW_SE=" _se[ldlcbeta]',
    'display "IVW_K=" e(k)',
    # 3. mregger (slope + intercept)
    "mregger chdbeta ldlcbeta [aw=1/(chdse^2)] if sel1==1",
    'display "EGG_B=" _b[slope]',
    'display "EGG_SE=" _se[slope]',
    'display "EGG_C=" _b[_cons]',
    'display "EGG_CSE=" _se[_cons]',
    # 4. mrmedian (unweighted, weighted, penalized weighted)
    "mrmedian chdbeta chdse ldlcbeta ldlcse if sel1==1, reps(50) seed(12345)",
    'display "MED_U=" _b[beta]',
    "mrmedian chdbeta chdse ldlcbeta ldlcse if sel1==1, weighted reps(50) seed(12345)",
    'display "MED_W=" _b[beta]',
    "mrmedian chdbeta chdse ldlcbeta ldlcse if sel1==1, penweighted reps(50) seed(12345)",
    'display "MED_P=" _b[beta]'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Exact StataNow/MP 19.5 ground truth from cscripts/mrivests.log, mregger.log, mrmedian.log
  expect_equal(w19_grab(res$lines, "IV1"), 0.36363636, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "IVSE1"), 0.41620702, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "IV184"), -0.12597403, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "IVSE184"), 0.66640612, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "IVW_K"), 73)
  expect_equal(w19_grab(res$lines, "IVW_B"), 0.4815055, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "IVW_SE"), 0.0597994, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "EGG_B"), 0.6173131, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "EGG_SE"), 0.1034573, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "EGG_C"), -0.0087706, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "EGG_CSE"), 0.0054812, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "MED_U"), 0.4285714, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "MED_W"), 0.4582573, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "MED_P"), 0.4569970, tolerance = 1e-6)
})

test_that("wave19: bbieri-stataprojecttemplate reproduces bundled Stata log_analyze.log to 7 digits", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbieri-stataprojecttemplate", "files")
  estout <- file.path(root, "corpus", "projects", "estout-benjann", "files")
  skip_if_not(dir.exists(pkg) && dir.exists(estout), "bbieri-stataprojecttemplate or estout not present")

  workdir <- tempfile("dodo-w19-bbieri-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  tex_out <- file.path(workdir, "example.tex")
  writeLines(c(
    sprintf('adopath ++ "%s"', estout),
    sprintf('use "%s", clear', file.path(pkg, "Data", "2_Out", "income_democracy_clean.dta")),
    "egen country_id = group(country), label lname(country)",
    "xtset country_id year",
    "xtreg log_gdppc log_pop age_1 educ, vce(robust)",
    'display "N=" e(N)',
    'display "NG=" e(N_g)',
    'display "B_POP=" _b[log_pop]',
    'display "SE_POP=" _se[log_pop]',
    'display "B_AGE=" _b[age_1]',
    'display "SE_AGE=" _se[age_1]',
    'display "B_EDU=" _b[educ]',
    'display "SE_EDU=" _se[educ]',
    'display "B_CON=" _b[_cons]',
    'display "SE_CON=" _se[_cons]',
    'display "SU=" e(sigma_u)',
    'display "SE=" e(sigma_e)',
    'display "RHO=" e(rho)',
    'display "R2W=" e(r2_w)',
    'display "R2B=" e(r2_b)',
    'display "R2O=" e(r2_o)',
    "eststo panelestexample1: quietly xtreg log_gdppc log_pop age_1 educ, vce(robust)",
    "eststo panelestexample2: quietly xtreg log_gdppc log_pop age_1 age_2 educ, vce(robust)",
    sprintf('esttab using "%s", label nostar replace', tex_out)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(file.exists(tex_out))

  # Bundled Stata ground truth from Logs/2_Analysis/log_analyze.log
  expect_equal(w19_grab(res$lines, "N"), 683)
  expect_equal(w19_grab(res$lines, "NG"), 96)
  expect_equal(w19_grab(res$lines, "B_POP"), -0.0682248, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "SE_POP"), 0.0327700, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "B_AGE"), -4.446542, tolerance = 1e-5)
  expect_equal(w19_grab(res$lines, "SE_AGE"), 0.6315462, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "B_EDU"), 0.1274858, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "SE_EDU"), 0.0185770, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "B_CON"), 9.929596, tolerance = 1e-5)
  expect_equal(w19_grab(res$lines, "SE_CON"), 0.4236138, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "SU"), 0.44308786, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "SE"), 0.20871629, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "RHO"), 0.81840589, tolerance = 1e-6)
  expect_equal(w19_grab(res$lines, "R2W"), 0.5603, tolerance = 1e-4)
  expect_equal(w19_grab(res$lines, "R2B"), 0.7916, tolerance = 1e-4)
  expect_equal(w19_grab(res$lines, "R2O"), 0.7707, tolerance = 1e-4)
})

test_that("wave19: reifjulian-my-project 4-stage pipeline reproduces bundled Stata LaTeX tables", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "reifjulian-my-project", "files")
  skip_if_not(dir.exists(pkg), "reifjulian-my-project not present")

  workdir <- tempfile("dodo-w19-reif-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(file.path(pkg, "analysis"), workdir, recursive = TRUE)
  an_dir <- file.path(workdir, "analysis")
  # Remove pre-existing output tables so we verify Dodo creates them from scratch
  unlink(file.path(an_dir, "results", "tables", "my_summary_stats.tex"))
  unlink(file.path(an_dir, "results", "tables", "my_regressions.tex"))
  unlink(file.path(an_dir, "results", "intermediate", "my_regressions.dta"))

  driver <- file.path(an_dir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(root, "corpus", "projects", "estout-benjann", "files")),
    sprintf('adopath ++ "%s"', file.path(root, "corpus", "projects", "reifjulian-texsave", "files")),
    sprintf('adopath ++ "%s"', file.path(root, "corpus", "projects", "reifjulian-svret", "files")),
    sprintf('adopath ++ "%s"', file.path(root, "corpus", "projects", "reifjulian-regsave", "files")),
    sprintf('global MyProject "%s"', an_dir),
    "global DisableR 1",
    'do "$MyProject/scripts/1_process_raw_data.do"',
    'do "$MyProject/scripts/2_clean_data.do"',
    'do "$MyProject/scripts/3_regressions.do"',
    'do "$MyProject/scripts/4_make_tables_figures.do"'
  ), driver)

  res <- run_dodo(driver, an_dir, quiet = FALSE, extra_args = "--allow-gui-noop")
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  got_reg_tex <- file.path(an_dir, "results", "tables", "my_regressions.tex")
  ref_reg_tex <- file.path(pkg, "analysis", "results", "tables", "my_regressions.tex")
  got_sum_tex <- file.path(an_dir, "results", "tables", "my_summary_stats.tex")
  ref_sum_tex <- file.path(pkg, "analysis", "results", "tables", "my_summary_stats.tex")
  expect_true(file.exists(got_reg_tex))
  expect_true(file.exists(got_sum_tex))
  expect_true(file.exists(file.path(an_dir, "results", "intermediate", "my_regressions.dta")))

  # Verify generated LaTeX regression table matches bundled Stata output verbatim
  got_reg <- paste(readLines(got_reg_tex, warn = FALSE), collapse = "\n")
  ref_reg <- paste(readLines(ref_reg_tex, warn = FALSE), collapse = "\n")
  expect_true(grepl("--329\\*\\*\\*&238&--250\\*\\*&--19\\.8", got_reg))
  expect_true(grepl("4\\.42\\*\\*\\*&&5\\.16\\*\\*\\*", got_reg))
  expect_true(grepl("0\\.254&0\\.483&0\\.399&0\\.785", got_reg))
  expect_equal(trimws(got_reg), trimws(ref_reg))

  got_sum <- paste(readLines(got_sum_tex, warn = FALSE), collapse = "\n")
  ref_sum <- paste(readLines(ref_sum_tex, warn = FALSE), collapse = "\n")
  expect_equal(trimws(got_sum), trimws(ref_sum))
})

test_that("wave19: renacorza-stata reproduces bundled Stata tarea_a5.log with UTF-8 Spanish text", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "renacorza-stata", "files")
  skip_if_not(dir.exists(pkg), "renacorza-stata not present")

  workdir <- tempfile("dodo-w19-rena-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(pkg, full.names = TRUE), workdir, recursive = TRUE)
  unlink(file.path(workdir, "output", "tarea_a5.log"))

  res <- run_dodo(
    file.path(workdir, "scripts", "tarea_a5.do"),
    workdir,
    quiet = FALSE,
    extra_args = "--allow-gui-noop"
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out_log <- file.path(workdir, "output", "tarea_a5.log")
  expect_true(file.exists(out_log))
  txt <- paste(res$lines, collapse = "\n")

  # Match bundled Stata output/tarea_a5.log ground truth
  expect_true(grepl("655290\\.9", txt))
  expect_true(grepl("12\\.7333", txt))
  expect_true(grepl("25\\.7833", txt))
  expect_true(grepl("651944\\.4", txt))
  expect_true(grepl("0\\.6767", txt))
  expect_true(grepl("-0\\.0875", txt))
  expect_true(grepl("-0\\.1171", txt))
  expect_true(grepl("Construcci", txt))
  expect_true(grepl("Educaci", txt))
})
